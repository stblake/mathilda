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

struct AutoCompiled {
    CompiledProgram* prog;
    size_t           nvars;
    bool             real_result;   /* result type is CT_REAL → all-real fast path */
    CompileType      arg_type;      /* CT_REAL, or CT_COMPLEX for an _z program */
};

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
    const char** names = malloc(nvars * sizeof(*names));
    CompileType* types = malloc(nvars * sizeof(*types));
    if (!names || !types) { free(names); free(types); return NULL; }
    for (size_t i = 0; i < nvars; i++) {
        if (!vars[i] || vars[i]->type != EXPR_SYMBOL) { free(names); free(types); return NULL; }
        names[i] = intern_symbol(vars[i]->data.symbol.name);
        types[i] = argt;
    }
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
    CompiledProgram* prog = compile_expr_prec(body, names, types, nvars, ac_flags, prec_bits);
    free(names); free(types);
    if (!prog) {
        if (prec_bits > 0) g_prec_bails++;
        ac_report_bail(body);
        return NULL;
    }

    AutoCompiled* ac = calloc(1, sizeof *ac);
    if (!ac) { compiled_free(prog); return NULL; }
    ac->prog = prog;
    ac->nvars = nvars;
    ac->arg_type = argt;
    /* The unboxed entry point needs an all-Real SIGNATURE, not just a real
     * result — a complex-argument program never qualifies. */
    ac->real_result = (argt == CT_REAL) && (compiled_result_type(prog) == CT_REAL);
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
    CompileValue args[AC_MAX_VARS], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_INT; args[i].v.i = (long long)xs[i]; }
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
    CompileValue args[AC_MAX_VARS], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_INT; args[i].v.i = (long long)xs[i]; }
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
    CompileValue args[AC_MAX_VARS], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_REAL; args[i].v.r = xs[i]; }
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
    CompileValue args[AC_MAX_VARS], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_REAL; args[i].v.r = xs[i]; }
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
    CompileValue args[AC_MAX_VARS], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_REAL; args[i].v.r = xs[i]; }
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
    CompiledProgram* prog = compile_expr_prec(expr, NULL, NULL, 0, ac_flags, 0);
    if (!prog) { ac_report_bail(expr); return NULL; }
    /* Only a genuine machine-number total may leave the compiled path.  A CT_INT
     * result is an exact integer sum/product and must stay on the interpreter
     * (exact bignum); CT_BOOL / array / managed cannot be a scalar total. */
    CompileType rt = compiled_result_type(prog);
    if (rt != CT_REAL && rt != CT_COMPLEX) { compiled_free(prog); return NULL; }

    CompileValue o;
    Expr* out = NULL;
    if (compiled_eval(prog, NULL, &o)) {   /* zero-arg program: no args to load */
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
    return out;
}

bool autocompiled_eval_z(const AutoCompiled* ac, const double _Complex* zs,
                         double _Complex* out) {
    if (!ac || ac->arg_type != CT_COMPLEX || ac->nvars > AC_MAX_VARS) return false;
    CompileValue args[AC_MAX_VARS], o;
    for (size_t i = 0; i < ac->nvars; i++) { args[i].type = CT_COMPLEX; args[i].v.z = zs[i]; }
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
