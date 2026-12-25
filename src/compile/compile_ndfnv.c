/* Mathilda — Compile[]: VARIADIC delegated heads (A_NDFNV).
 *
 * The fixed-shape delegation tables in compile_ndtables.c lower a head whose
 * call is one array plus trailing integers (ND_FNS) or exactly two arrays
 * (ND_FN2S). The signal-processing heads do not fit either: RecurrenceFilter
 * takes a ragged coefficient PAIR and a signal, PolyphaseFilter a kernel, a
 * signal and a {p, q} literal, WindowSequence a window spec and a length, and
 * most of them take option rules. One unlowerable head sends a whole body to
 * the interpreter (the compilable subset is a cliff), so the alternative to
 * this table was a long BASELINE of numeric heads that could not compile.
 *
 * One row per call SHAPE: `sig` spells each argument's kind (see
 * compile_internal.h, NdFnVSpec). Matching is by head name and argument count,
 * then by the inferred type of every argument; the first matching row wins.
 * The emitted instruction carries a program-owned NdFnVSite that says, per
 * argument, where its value comes from at run time — the array run, the scalar
 * run, or an evaluated compile-time literal — so the VM rebuilds exactly the
 * call the interpreter would have evaluated and hands it to the same entry
 * point the REPL uses. The compiled subset of these heads is therefore the
 * interpreted one by construction, as for every delegated head.
 */
#include "compile_emit.h"
#include "../eval.h"
#include "../sym_names.h"
#include "../convolutions.h"   /* builtin_list_convolve / _correlate */
#include "../signal/signal_internal.h"
#include "../message.h"     /* mth_msg_suppress_push / _pop */
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ *
 *  The table                                                          *
 * ------------------------------------------------------------------ */
static const NdFnVSpec ND_FNVS[] = {
    /* ListConvolve / ListCorrelate with an overhang and/or a padding: the
     * two-array form is ND_FN2S's.  The overhang k is an Integer register or
     * a literal {kL, kR}; the padding is a literal (a number, a cyclic list
     * or {}).  Exact over an int64 pair (conv_exact_int), as in ND_FN2S. */
    { "ListConvolve",  "aai",  builtin_list_convolve,  'S', 0, 1, 0 },
    { "ListConvolve",  "aak",  builtin_list_convolve,  'S', 0, 1, 0 },
    { "ListConvolve",  "aaik", builtin_list_convolve,  'S', 0, 1, 0 },
    { "ListConvolve",  "aakk", builtin_list_convolve,  'S', 0, 1, 0 },
    { "ListCorrelate", "aai",  builtin_list_correlate, 'S', 0, 1, 0 },
    { "ListCorrelate", "aak",  builtin_list_correlate, 'S', 0, 1, 0 },
    { "ListCorrelate", "aaik", builtin_list_correlate, 'S', 0, 1, 0 },
    { "ListCorrelate", "aakk", builtin_list_correlate, 'S', 0, 1, 0 },
    /* A literal kernel that does not type as a compiled vector ({0.5, 1, 0.5},
     * mixed machine types; ND_FN2S takes every kernel that does), passed to
     * the builtin as the interpreter sees it. Such a kernel is never all
     * integer, so the answer is inexact: 'W'. A complex kernel over real data
     * answers complex, which the VM's dtype check turns into a decline. */
    { "ListConvolve",  "ka",   builtin_list_convolve,  'W', 0, 1, 0 },
    { "ListCorrelate", "ka",   builtin_list_correlate, 'W', 0, 1, 0 },
#define SIGNAL_NDFNV_ROWS
#include "../signal/signal_compile_rows.h"
#undef SIGNAL_NDFNV_ROWS
};
#define N_FNVS (sizeof ND_FNVS / sizeof ND_FNVS[0])

const char* nd_fnv_head_name(const void* imm) {
    const NdFnVSite* s = (const NdFnVSite*)imm;
    return (s && s->spec) ? s->spec->head : NULL;
}

void compile_ndfnv_site_free(NdFnVSite* s) {
    if (!s) return;
    for (int i = 0; i < s->nargs; i++) expr_free(s->lit[i]);
    free(s);
}

/* ------------------------------------------------------------------ *
 *  Matching                                                           *
 * ------------------------------------------------------------------ */

static bool is_list2(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* Free of every name the body binds: no argument, no Module/With/Block local,
 * no pure-function slot. Such an expression has one value for the whole life
 * of the program, so it can be evaluated once at compile time. */
static bool is_literal(const Ctx* c, const Expr* e) {
    switch (e->type) {
        case EXPR_SYMBOL: {
            const char* nm = e->data.symbol.name;
            CompileType t; bool b;
            if (arg_find(c, nm) >= 0) return false;
            if (scope_find(c, nm, &t, &b) >= 0) return false;
            return true;
        }
        case EXPR_FUNCTION: {
            const Expr* h = e->data.function.head;
            if (h->type == EXPR_SYMBOL && (h->data.symbol.name == SYM_Slot
                                           || h->data.symbol.name == SYM_SlotSequence))
                return false;
            if (!is_literal(c, h)) return false;
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (!is_literal(c, e->data.function.args[i])) return false;
            return true;
        }
        default:
            return true;
    }
}

static bool elem_ok(unsigned elems, CompileType t) {
    CompileType el = CT_ELEM(t);
    if (el == CT_BOOL) return false;
    return elems == 0 || (elems & (1u << (unsigned)el)) != 0;
}

static bool arr_kind_ok(char k, unsigned elems, CompileType t) {
    if (!CT_IS_ARRAY(t) || !elem_ok(elems, t)) return false;
    int r = CT_RANK(t);
    if (k == 'a') return r == 1;
    if (k == 'm') return r == 2;
    if (k == 'v') return r == 1 || r == 2;
    return false;
}

static CompileType widen(CompileType a, CompileType b) {
    if (a == CT_COMPLEX || b == CT_COMPLEX) return CT_COMPLEX;
    if (a == CT_REAL || b == CT_REAL) return CT_REAL;
    return CT_INT;
}

/* Does row `s` match the call?  On success *rt is the result type and, when
 * `argt` is non-NULL, argt[i] the inferred type of each argument ('P': its
 * first array's). */
static bool row_match(Ctx* c, const NdFnVSpec* s, Expr** A, size_t na,
                      CompileType* argt, CompileType* rt) {
    size_t ns = strlen(s->sig);
    if (ns != na || na > NDFNV_MAX_ARGS) return false;
    CompileType promote = CT_ERR;
    for (size_t i = 0; i < na; i++) {
        char k = s->sig[i];
        CompileType t = CT_ERR;
        switch (k) {
            case 'a': case 'm': case 'v':
                if (!infer_type(c, A[i], &t) || !arr_kind_ok(k, s->elems, t)) return false;
                promote = (promote == CT_ERR) ? CT_ELEM(t) : widen(promote, CT_ELEM(t));
                break;
            case 'P': {
                if (!is_list2(A[i])) return false;
                CompileType t0, t1;
                if (!infer_type(c, A[i]->data.function.args[0], &t0)
                    || !infer_type(c, A[i]->data.function.args[1], &t1)
                    || !arr_kind_ok('a', s->elems, t0) || !arr_kind_ok('a', s->elems, t1))
                    return false;
                t = t0;
                promote = (promote == CT_ERR) ? CT_ELEM(t0) : widen(promote, CT_ELEM(t0));
                promote = widen(promote, CT_ELEM(t1));
                break;
            }
            case 'i':
                if (!infer_type(c, A[i], &t) || t != CT_INT) return false;
                break;
            case 'r':
                if (!infer_type(c, A[i], &t) || (t != CT_INT && t != CT_REAL)) return false;
                break;
            case 'k':
                if (!is_literal(c, A[i])) return false;
                break;
            default:
                return false;
        }
        if (argt) argt[i] = t;
    }
    /* Result element type and rank. */
    CompileType el;
    switch (s->res_elem) {
        case 'R': el = CT_REAL; break;
        case 'C': el = CT_COMPLEX; break;
        case 'I': el = CT_INT; break;
        case 'S': if (promote == CT_ERR) return false; el = promote; break;
        case 'W': if (promote == CT_ERR) return false;
                  el = (promote == CT_INT) ? CT_REAL : promote; break;
        default: return false;
    }
    int rank = s->res_rank;
    if (rank == 0) {
        if (s->data_arg < 0 || (size_t)s->data_arg >= na) return false;
        CompileType dt;
        const Expr* d = A[s->data_arg];
        if (s->sig[s->data_arg] == 'P') d = d->data.function.args[0];
        if (!infer_type(c, d, &dt) || !CT_IS_ARRAY(dt)) return false;
        rank = CT_RANK(dt);
    }
    if (rank < 1 || rank > CT_MAX_RANK) return false;
    *rt = CT_ARRAY(el, rank);
    return true;
}

static const NdFnVSpec* find_row(Ctx* c, const char* h, Expr** A, size_t na,
                                 CompileType* rt, bool* head_known) {
    *head_known = false;
    for (size_t i = 0; i < N_FNVS; i++) {
        if (strcmp(h, ND_FNVS[i].head) != 0) continue;
        *head_known = true;
        if (row_match(c, &ND_FNVS[i], A, na, NULL, rt)) return &ND_FNVS[i];
    }
    return NULL;
}

/* ------------------------------------------------------------------ *
 *  Scalar rows: a machine-scalar data argument, parameters planned    *
 * ------------------------------------------------------------------ */
/* The same heads at SCALAR shape -- ChirpSignal[t, {f0, t1, f1}] with t a
 * machine real -- cannot go through A_NDFNV, whose result is an array, and
 * rebuilding and delegating the whole call per sample would cost the
 * interpreter's price in the innermost loop. Instead the head's planner (in
 * src/signal/) reads the literal parameters ONCE, at compile time, into the
 * prefix of an OP_KERNN operand run; the data argument (and any parameter
 * the row allows at run time) fills its slot from a register. The kernel
 * evaluates through the builtin's own value function, so the compiled value
 * is the interpreter's bit for bit. A literal the builtin rejects makes the
 * planner decline, and the call stays with the interpreter, which reports it. */
typedef int (*PKernPlan)(Expr* call, double* run, signed char* slot_arg);
typedef struct {
    const char* head;
    int         min_na, max_na;
    unsigned    rt_args;          /* arguments that may be run-time scalars */
    PKernPlan   plan;
    kfn_cn      kern;
} PKernSpec;

static const PKernSpec PKERNS[] = {
#define SIGNAL_PKERN_ROWS
#include "../signal/signal_compile_rows.h"
#undef SIGNAL_PKERN_ROWS
};
#define N_PKERNS (sizeof PKERNS / sizeof PKERNS[0])

typedef struct {
    const PKernSpec* spec;
    int         n;                              /* run length */
    double      run[KERNN_MAX_OPERANDS];
    signed char slot_arg[KERNN_MAX_OPERANDS];
    bool        rt[NDFNV_MAX_ARGS];             /* argument i is a run-time scalar */
} PKernPlanned;

/* Is the call one of the rows at scalar shape?  On success *pl holds the run
 * the planner built (a run-time argument's slot holds a placeholder). */
static bool pkern_plan(Ctx* c, const char* h, Expr** A, size_t na, PKernPlanned* pl) {
    const PKernSpec* sp = NULL;
    for (size_t i = 0; i < N_PKERNS; i++)
        if (strcmp(h, PKERNS[i].head) == 0 && (int)na >= PKERNS[i].min_na
            && (int)na <= PKERNS[i].max_na) { sp = &PKERNS[i]; break; }
    if (!sp || na > NDFNV_MAX_ARGS) return false;
    for (size_t i = 0; i < na; i++) {
        pl->rt[i] = false;
        if (is_literal(c, A[i])) continue;
        CompileType t;
        if (!((sp->rt_args >> i) & 1u) || !infer_type(c, A[i], &t)
            || (t != CT_INT && t != CT_REAL)) return false;
        pl->rt[i] = true;
    }
    /* The call the planner reads: literals evaluated, run-time arguments a
     * placeholder 1. (valid for every row's run-time parameters). Quiet: a
     * decline here is the interpreter's to report, at run time. */
    Expr* args[NDFNV_MAX_ARGS];
    for (size_t i = 0; i < na; i++) {
        args[i] = pl->rt[i] ? expr_new_real(1.0) : evaluate(A[i]);
        if (!args[i]) {
            for (size_t j = 0; j < i; j++) expr_free(args[j]);
            return false;
        }
    }
    Expr* call = expr_new_function(expr_new_symbol(sp->head), args, na);
    if (!call) return false;
    /* The data argument must be a machine scalar: an array is A_NDFNV's. */
    bool scalar_data = call->data.function.args[0]->type == EXPR_REAL
                    || call->data.function.args[0]->type == EXPR_INTEGER;
    mth_msg_suppress_push();
    int n = scalar_data ? sp->plan(call, pl->run, pl->slot_arg) : -1;
    mth_msg_suppress_pop();
    expr_free(call);
    if (n < 2 || n > KERNN_MAX_OPERANDS || pl->slot_arg[n - 1] != 0) return false;
    pl->spec = sp; pl->n = n;
    return true;
}

static int infer_pkern(Ctx* c, const char* h, Expr** A, size_t na, CompileType* out) {
    PKernPlanned pl;
    if (!pkern_plan(c, h, A, na, &pl)) return 0;
    *out = CT_REAL;
    return 1;
}

/* Lower into one OP_KERNN (or, when the data argument is a strip-mined tile,
 * one OP_VKERNN_R with the tile in the last slot). The run's registers are
 * reserved first, because each operand's own lowering needs temporaries
 * above it (the PowerMod / DirichletL discipline). */
static int emit_pkern(Ctx* c, const char* h, Expr** A, size_t na, Val* out) {
    PKernPlanned pl;
    if (!pkern_plan(c, h, A, na, &pl)) return 0;
    Slot z; memset(&z, 0, sizeof z);
    int n = pl.n;
    int base = alloc_temp(c);
    for (int k = 1; k < n; k++) (void)alloc_temp(c);
    int after = c->temp_top;
    for (int s = 0; s < n - 1 && c->ok; s++) {
        int ai = pl.slot_arg[s];
        Val v;
        if (ai >= 0 && pl.rt[ai]) {
            if (!emit(c, A[ai], &v)) return -1;
            if (val_is_tile(v)) { c->ok = false; return -1; }   /* parameters broadcast only */
            coerce(c, &v, CT_REAL);
        } else {
            Slot k; memset(&k, 0, sizeof k); k.r = pl.run[s];
            v = emit_const(c, k, CT_REAL);
        }
        if (!c->ok) return -1;
        ins(c, OP_MOVE, (uint32_t)(base + s), (uint32_t)v.reg, 0, z);
        c->temp_top = after;
    }
    if (!c->ok) return -1;
    Val vd;
    if (!emit(c, A[0], &vd)) return -1;
    coerce(c, &vd, CT_REAL);
    if (!c->ok) return -1;
    Slot kp; memset(&kp, 0, sizeof kp); kp.p = (const void*)pl.spec->kern;
    if (val_is_tile(vd)) {
        int dst = alloc_tile(c);
        ins_f(c, OP_VKERNN_R, (uint16_t)(n - 1), (uint32_t)dst, (uint32_t)base, (uint32_t)vd.reg, kp);
        c->temp_top = (base - c->nlocals);
        out->reg = dst; out->tmp = true; out->type = CT_REAL;
        return c->ok ? 1 : -1;
    }
    ins(c, OP_MOVE, (uint32_t)(base + n - 1), (uint32_t)vd.reg, 0, z);
    c->temp_top = (base - c->nlocals) + 1;
    ins_f(c, OP_KERNN, (uint16_t)n, (uint32_t)base, (uint32_t)base, 0, kp);
    out->reg = base; out->tmp = true; out->type = CT_REAL;
    return c->ok ? 1 : -1;
}

/* ------------------------------------------------------------------ *
 *  Inference                                                          *
 * ------------------------------------------------------------------ */

int infer_ndfnv(Ctx* c, const char* h, Expr** A, size_t na, CompileType* out) {
    bool known;
    CompileType rt;
    const NdFnVSpec* s = find_row(c, h, A, na, &rt, &known);
    if (!s) return infer_pkern(c, h, A, na, out);   /* scalar shape, or not ours */
    (void)known;
    *out = rt;
    return 1;
}

/* ------------------------------------------------------------------ *
 *  Emission                                                           *
 * ------------------------------------------------------------------ */

static bool own_site(Ctx* c, NdFnVSite* s) {
    if (c->nvsites == c->vsites_cap) {
        int nc = c->vsites_cap ? c->vsites_cap * 2 : 4;
        NdFnVSite** np = realloc(c->vsites, (size_t)nc * sizeof *np);
        if (!np) return false;
        c->vsites = np; c->vsites_cap = nc;
    }
    c->vsites[c->nvsites++] = s;
    return true;
}

/* Lower one array operand into the next slot of the run.  A temp already
 * sits there (the array bank is a LIFO and the operand's own temporaries are
 * released before it returns); a borrowed array (an argument, a scope
 * binding) gets an owned reference in a fresh slot, so the run can be freed
 * uniformly. */
static bool emit_run_operand(Ctx* c, const Expr* e, int want_reg) {
    Val v;
    if (!emit(c, e, &v) || !c->ok) return false;
    if (!CT_IS_ARRAY(v.type)) { c->ok = false; return false; }
    Slot z; memset(&z, 0, sizeof z);
    if (v.tmp) {
        if (v.reg != want_reg) { c->ok = false; return false; }
        return true;
    }
    int r = alloc_arr(c);
    if (r != want_reg) { c->ok = false; return false; }
    ins(c, OP_A_RETAIN, (uint32_t)r, (uint32_t)v.reg, 0, z);
    return true;
}

int emit_ndfnv(Ctx* c, const char* h, Expr** A, size_t na, Val* out) {
    bool known;
    CompileType rt;
    const NdFnVSpec* sp = find_row(c, h, A, na, &rt, &known);
    if (!sp) return emit_pkern(c, h, A, na, out);
    (void)known;

    NdFnVSite* site = calloc(1, sizeof *site);
    if (!site) { c->ok = false; return -1; }
    site->spec = sp; site->nargs = (int)na; site->result = rt;
    if (!own_site(c, site)) { compile_ndfnv_site_free(site); c->ok = false; return -1; }

    Slot z; memset(&z, 0, sizeof z);
    int arr_base_idx = c->arr_top;          /* the run starts at the current top */
    int sc_base = -1;
    for (size_t i = 0; i < na; i++) {
        char k = sp->sig[i];
        site->kind[i] = k;
        switch (k) {
            case 'a': case 'm': case 'v':
                if (!emit_run_operand(c, A[i], ARR_VREG + arr_base_idx + site->narr)) return -1;
                site->narr++;
                break;
            case 'P':
                for (int j = 0; j < 2; j++) {
                    if (!emit_run_operand(c, A[i]->data.function.args[j],
                                          ARR_VREG + arr_base_idx + site->narr)) return -1;
                    site->narr++;
                }
                break;
            case 'i': case 'r': {
                int r = alloc_temp(c);
                if (sc_base < 0) sc_base = r;
                if (r != sc_base + site->nsc) { c->ok = false; return -1; }
                Val v;
                if (!emit(c, A[i], &v) || !c->ok) return -1;
                if (k == 'r' && v.type == CT_INT) { coerce(c, &v, CT_REAL); if (!c->ok) return -1; }
                if (v.type != (k == 'i' ? CT_INT : CT_REAL)) { c->ok = false; return -1; }
                ins(c, OP_MOVE, (uint32_t)r, (uint32_t)v.reg, 0, z);
                free_if_tmp(c, v);
                site->sct[site->nsc++] = (unsigned char)(k == 'i' ? CT_INT : CT_REAL);
                break;
            }
            case 'k': {
                Expr* ev = evaluate(A[i]);
                if (!ev) { c->ok = false; return -1; }
                site->lit[i] = ev;
                break;
            }
            default:
                c->ok = false; return -1;
        }
    }

    Slot ip; memset(&ip, 0, sizeof ip); ip.p = site;
    int run_reg = ARR_VREG + arr_base_idx;
    int rout = alloc_arr(c);
    ins_f(c, OP_A_NDFNV, (uint16_t)site->nsc, (uint32_t)rout,
          (uint32_t)(sc_base < 0 ? 0 : sc_base), (uint32_t)run_reg, ip);
    if (site->nsc > 0) c->temp_top -= site->nsc;
    if (site->narr > 0) {
        /* Release the operand run and slide the result down to its base,
         * restoring the array bank's LIFO discipline. */
        for (int j = 0; j < site->narr; j++)
            ins(c, OP_ARR_FREE, (uint32_t)(run_reg + j), 0, 0, z);
        ins(c, OP_A_XFER, (uint32_t)run_reg, (uint32_t)rout, 0, z);
        c->arr_top = arr_base_idx + 1;
        rout = run_reg;
    }
    out->reg = rout; out->tmp = true; out->type = rt;
    out->built = (site->narr == 0);
    return c->ok ? 1 : -1;
}
