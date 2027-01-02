/* logic.c -- the n-ary connectives Nand / Nor / Xnor and the truth-table
 * services built on Boolean expressions:
 *
 *   Nand, Nor, Xnor            Not[And[...]], Not[Or[...]], Not[Xor[...]]
 *   BooleanTable[expr, vars]   the truth values over every assignment
 *   TautologyQ / SatisfiableQ  is expr True for every / some assignment
 *   BooleanMinimize[expr]      a minimal disjunctive normal form
 *
 * The decision procedures run a BIT-PARALLEL evaluator over the expression
 * tree: each variable is a 64-bit word holding its value in 64 assignments at
 * once, so the 2^n-row truth table costs 2^n / 64 tree walks of word
 * operations rather than 2^n calls to the evaluator.  A subexpression that is
 * not built from the connectives (x > 0, f[y]) is a Boolean variable in its
 * own right, as BooleanVariables treats it. */

#include "logic.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

/* Variable count past which a truth table is not attempted (2^28 rows). */
#define LOGIC_MAX_VARS 28

static bool is_sym(const Expr* e, const char* s) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == s;
}
static bool is_true(const Expr* e)  { return is_sym(e, SYM_True); }
static bool is_false(const Expr* e) { return is_sym(e, SYM_False); }

static Expr* mk_not(Expr* a) {
    Expr* na[1] = { a };
    return expr_new_function(expr_new_symbol(SYM_Not), na, 1);
}

/* ---- Nand / Nor / Xnor ---------------------------------------------------- */

/* Rebuild head[keep...] from borrowed pointers. */
static Expr* rebuild(const char* head, Expr** keep, size_t nk) {
    Expr** a = malloc(sizeof(Expr*) * (nk ? nk : 1));
    for (size_t i = 0; i < nk; i++) a[i] = expr_copy(keep[i]);
    Expr* r = expr_new_function(expr_new_symbol(head), a, nk);
    free(a);
    return r;
}

/* Nand[e1, e2, ...] = Not[And[e1, e2, ...]]: True as soon as any ei is False,
 * False when all are True; True arguments drop, and a single survivor e gives
 * !e.  Nand[] is False. */
Expr* builtin_nand(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    Expr** keep = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nk = 0;
    for (size_t i = 0; i < n; i++) {
        if (is_false(A[i])) { free(keep); return expr_new_symbol(SYM_True); }
        if (!is_true(A[i])) keep[nk++] = A[i];
    }
    Expr* r = NULL;
    if (nk == 0) r = expr_new_symbol(SYM_False);
    else if (nk == 1) r = mk_not(expr_copy(keep[0]));
    else if (nk < n) r = rebuild(SYM_Nand, keep, nk);
    free(keep);
    return r;
}

/* Nor[e1, e2, ...] = Not[Or[e1, e2, ...]]: False as soon as any ei is True,
 * True when all are False; False arguments drop, a single survivor e gives
 * !e.  Nor[] is True. */
Expr* builtin_nor(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    Expr** keep = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nk = 0;
    for (size_t i = 0; i < n; i++) {
        if (is_true(A[i])) { free(keep); return expr_new_symbol(SYM_False); }
        if (!is_false(A[i])) keep[nk++] = A[i];
    }
    Expr* r = NULL;
    if (nk == 0) r = expr_new_symbol(SYM_True);
    else if (nk == 1) r = mk_not(expr_copy(keep[0]));
    else if (nk < n) r = rebuild(SYM_Nor, keep, nk);
    free(keep);
    return r;
}

/* Xnor[e1, e2, ...] = Not[Xor[e1, e2, ...]]: True when an even number of the
 * ei are True.  Literal Booleans fold into a parity, duplicate pairs cancel
 * (a Xnor a contributes nothing), Xnor[] is True and Xnor[e] is !e.  With an
 * odd number of folded Trues the survivors' Xnor flips to their Xor. */
Expr* builtin_xnor(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    Expr** A = res->data.function.args;
    Expr** keep = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nk = 0;
    int parity = 0;
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        if (is_true(A[i]))  { parity ^= 1; changed = true; continue; }
        if (is_false(A[i])) { changed = true; continue; }
        bool cancelled = false;
        for (size_t j = 0; j < nk; j++)
            if (keep[j] && expr_eq(keep[j], A[i])) {
                keep[j] = NULL; cancelled = true; changed = true; break;
            }
        if (!cancelled) keep[nk++] = A[i];
    }
    size_t m = 0;
    for (size_t j = 0; j < nk; j++) if (keep[j]) keep[m++] = keep[j];
    Expr* r = NULL;
    if (m == 0) r = expr_new_symbol(parity ? SYM_False : SYM_True);
    else if (m == 1) r = parity ? expr_copy(keep[0]) : mk_not(expr_copy(keep[0]));
    else if (changed) r = rebuild(parity ? SYM_Xor : SYM_Xnor, keep, m);
    free(keep);
    return r;
}

/* ---- Boolean variables ---------------------------------------------------- */

/* The connectives the bit-parallel evaluator understands. */
static bool is_connective(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_And || h == SYM_Or || h == SYM_Xor || h == SYM_Nand || h == SYM_Nor ||
        h == SYM_Xnor || h == SYM_Equivalent) return true;
    if (h == SYM_Not) return n == 1;
    if (h == SYM_Implies) return n == 2;
    return false;
}

typedef struct { Expr** v; size_t n, cap; } VarSet;

static int varset_find(const VarSet* s, const Expr* e) {
    for (size_t i = 0; i < s->n; i++) if (expr_eq(s->v[i], e)) return (int)i;
    return -1;
}

static void varset_add(VarSet* s, Expr* e) {
    if (varset_find(s, e) >= 0) return;
    if (s->n == s->cap) {
        s->cap = s->cap ? 2 * s->cap : 8;
        s->v = realloc(s->v, sizeof(Expr*) * s->cap);
    }
    s->v[s->n++] = e;                      /* borrowed */
}

/* Collect the Boolean variables of e: every maximal subexpression that is not
 * a connective and not True/False. A number or string cannot be one: it is left
 * out, and bp_eval then reports that the expression is not Boolean. */
static void collect_vars(Expr* e, VarSet* s) {
    if (is_true(e) || is_false(e)) return;
    if (e->type != EXPR_SYMBOL && e->type != EXPR_FUNCTION) return;
    if (is_connective(e)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_vars(e->data.function.args[i], s);
        return;
    }
    varset_add(s, e);
}

static int cmp_expr_ptr(const void* a, const void* b) {
    return expr_compare(*(Expr* const*)a, *(Expr* const*)b);
}

/* Read a variable specification: a List of variables, or a single one. */
static bool read_vars(Expr* spec, VarSet* s) {
    if (spec->type == EXPR_FUNCTION && is_sym(spec->data.function.head, SYM_List)) {
        for (size_t i = 0; i < spec->data.function.arg_count; i++)
            varset_add(s, spec->data.function.args[i]);
        return true;
    }
    varset_add(s, spec);
    return true;
}

/* ---- bit-parallel evaluation ---------------------------------------------- */

/* Value of e in the 64 assignments whose variable words are w[0..nvars).
 * *ok goes false on a subexpression that is neither a connective, a literal,
 * nor one of the variables (possible only with an explicit variable list). */
static uint64_t bp_eval(Expr* e, const VarSet* vs, const uint64_t* w, bool* ok) {
    if (is_true(e)) return ~UINT64_C(0);
    if (is_false(e)) return 0;
    if (!is_connective(e)) {
        int k = varset_find(vs, e);
        if (k < 0) { *ok = false; return 0; }
        return w[k];
    }
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    Expr** A = e->data.function.args;
    if (h == SYM_Not) return ~bp_eval(A[0], vs, w, ok);
    if (h == SYM_Implies) {
        uint64_t p = bp_eval(A[0], vs, w, ok);
        return ~p | bp_eval(A[1], vs, w, ok);
    }
    uint64_t acc;
    if (h == SYM_And || h == SYM_Nand) {
        acc = ~UINT64_C(0);
        for (size_t i = 0; i < n; i++) acc &= bp_eval(A[i], vs, w, ok);
        return h == SYM_And ? acc : ~acc;
    }
    if (h == SYM_Or || h == SYM_Nor) {
        acc = 0;
        for (size_t i = 0; i < n; i++) acc |= bp_eval(A[i], vs, w, ok);
        return h == SYM_Or ? acc : ~acc;
    }
    if (h == SYM_Xor || h == SYM_Xnor) {
        acc = 0;
        for (size_t i = 0; i < n; i++) acc ^= bp_eval(A[i], vs, w, ok);
        return h == SYM_Xor ? acc : ~acc;
    }
    /* Equivalent: all equal = all ones or all zeros, lane by lane */
    uint64_t all1 = ~UINT64_C(0), all0 = ~UINT64_C(0);
    for (size_t i = 0; i < n; i++) {
        uint64_t v = bp_eval(A[i], vs, w, ok);
        all1 &= v; all0 &= ~v;
    }
    return all1 | all0;
}

/* Fill the variable words for the block of assignments starting at row
 * `base`.  Row t assigns variable i the value True iff bit (n-1-i) of t is 0,
 * which is BooleanTable's order (all True first, the last variable fastest). */
static void bp_words(size_t nv, uint64_t base, uint64_t* w) {
    for (size_t i = 0; i < nv; i++) {
        unsigned sh = (unsigned)(nv - 1 - i);
        uint64_t word = 0;
        for (unsigned j = 0; j < 64; j++)
            if ((((base + j) >> sh) & 1) == 0) word |= UINT64_C(1) << j;
        w[i] = word;
    }
}

/* Run the truth table of e over vs, calling visit(block value, valid-lane
 * mask, base row) for each block of 64 rows; visit returns false to stop
 * early.  Returns false if e is not a Boolean function of vs. */
typedef bool (*BlockVisit)(uint64_t val, uint64_t mask, uint64_t base, void* ctx);

static bool bp_table(Expr* e, const VarSet* vs, BlockVisit visit, void* ctx) {
    size_t nv = vs->n;
    uint64_t rows = UINT64_C(1) << nv;
    uint64_t w[LOGIC_MAX_VARS + 1];
    for (uint64_t base = 0; base < rows; base += 64) {
        bp_words(nv, base, w);
        bool ok = true;
        uint64_t v = bp_eval(e, vs, w, &ok);
        if (!ok) return false;
        uint64_t mask = rows - base >= 64 ? ~UINT64_C(0) : ((UINT64_C(1) << (rows - base)) - 1);
        if (!visit(v, mask, base, ctx)) break;
    }
    return true;
}

static bool visit_all_true(uint64_t v, uint64_t mask, uint64_t base, void* ctx) {
    (void)base;
    if ((v & mask) != mask) { *(bool*)ctx = false; return false; }
    return true;
}
static bool visit_any_true(uint64_t v, uint64_t mask, uint64_t base, void* ctx) {
    (void)base;
    if (v & mask) { *(bool*)ctx = true; return false; }
    return true;
}

/* Shared argument handling for TautologyQ / SatisfiableQ / BooleanMinimize:
 * the expression and its variable set (explicit, or BooleanVariables in
 * canonical order).  Returns false (stay unevaluated) on a bad call or too
 * many variables. */
static bool logic_setup(Expr* res, const char* head, Expr** e_out, VarSet* vs) {
    if (res->type != EXPR_FUNCTION) return false;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) {
        mth_message(head, "argt", "%s called with %zu arguments; 1 or 2 arguments are expected.",
                    head, argc);
        return false;
    }
    Expr* e = res->data.function.args[0];
    if (argc == 2) read_vars(res->data.function.args[1], vs);
    else {
        collect_vars(e, vs);
        if (vs->n > 1) qsort(vs->v, vs->n, sizeof(Expr*), cmp_expr_ptr);
    }
    if (vs->n > LOGIC_MAX_VARS) {
        free(vs->v);
        return false;
    }
    *e_out = e;
    return true;
}

/* TautologyQ[expr] / TautologyQ[expr, vars]: True if expr is True for every
 * assignment of True/False to its Boolean variables, False otherwise. */
Expr* builtin_tautologyq(Expr* res) {
    VarSet vs = { NULL, 0, 0 };
    Expr* e;
    if (!logic_setup(res, "TautologyQ", &e, &vs)) return NULL;
    bool all = true;
    bool boolean = bp_table(e, &vs, visit_all_true, &all);
    free(vs.v);
    return expr_new_symbol(boolean && all ? SYM_True : SYM_False);
}

/* SatisfiableQ[expr] / SatisfiableQ[expr, vars]: True if some assignment of
 * True/False to the Boolean variables makes expr True. */
Expr* builtin_satisfiableq(Expr* res) {
    VarSet vs = { NULL, 0, 0 };
    Expr* e;
    if (!logic_setup(res, "SatisfiableQ", &e, &vs)) return NULL;
    bool any = false;
    bool boolean = bp_table(e, &vs, visit_any_true, &any);
    free(vs.v);
    return expr_new_symbol(boolean && any ? SYM_True : SYM_False);
}

/* ---- BooleanTable --------------------------------------------------------- */

/* BooleanTable[expr, {a1, ..., an}] gives the values of expr for every
 * assignment of True/False to the ai, in the order of Tuples[{True, False},
 * n].  BooleanTable[expr] uses the Boolean variables of expr.  HoldAll: each
 * row is evaluated as Block[{a1 = v1, ...}, expr], so expr may contain other,
 * non-Boolean parts. */
Expr* builtin_booleantable(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) {
        mth_message("BooleanTable", "argt",
                    "BooleanTable called with %zu arguments; 1 or 2 arguments are expected.", argc);
        return NULL;
    }
    Expr* body = res->data.function.args[0];
    VarSet vs = { NULL, 0, 0 };
    Expr* spec_eval = NULL;
    if (argc == 2) {
        spec_eval = evaluate(res->data.function.args[1]);
        read_vars(spec_eval, &vs);
    } else {
        /* body is held: a symbol that stands for an expression is not itself a
         * variable. The variables borrowed below live in spec_eval. */
        spec_eval = evaluate(body);
        collect_vars(spec_eval, &vs);
        if (vs.n > 1) qsort(vs.v, vs.n, sizeof(Expr*), cmp_expr_ptr);
    }
    for (size_t i = 0; i < vs.n; i++)
        if (vs.v[i]->type != EXPR_SYMBOL) {    /* Block needs symbols */
            free(vs.v); if (spec_eval) expr_free(spec_eval);
            return NULL;
        }
    if (vs.n > 20) {
        free(vs.v); if (spec_eval) expr_free(spec_eval);
        return NULL;
    }
    size_t rows = (size_t)1 << vs.n;
    Expr** out = malloc(sizeof(Expr*) * rows);
    for (size_t t = 0; t < rows; t++) {
        Expr** sets = malloc(sizeof(Expr*) * (vs.n ? vs.n : 1));
        for (size_t i = 0; i < vs.n; i++) {
            bool val = ((t >> (vs.n - 1 - i)) & 1) == 0;
            Expr* sa[2] = { expr_copy(vs.v[i]), expr_new_symbol(val ? SYM_True : SYM_False) };
            sets[i] = expr_new_function(expr_new_symbol(SYM_Set), sa, 2);
        }
        Expr* locals = expr_new_function(expr_new_symbol(SYM_List), sets, vs.n);
        free(sets);
        Expr* ba[2] = { locals, expr_copy(body) };
        Expr* blk = expr_new_function(expr_new_symbol(SYM_Block), ba, 2);
        out[t] = evaluate(blk);
        expr_free(blk);
    }
    free(vs.v);
    if (spec_eval) expr_free(spec_eval);
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), out, rows);
    free(out);
    return r;
}

/* ---- BooleanMinimize ------------------------------------------------------ */

/* A product term over n variables: `care` marks the variables it mentions and
 * `val` their required values (1 = the variable, 0 = its negation). */
typedef struct { uint32_t care, val; } Implicant;

static bool visit_collect(uint64_t v, uint64_t mask, uint64_t base, void* ctx) {
    uint8_t* tt = ctx;
    v &= mask;
    for (unsigned j = 0; j < 64 && v; j++, v >>= 1) if (v & 1) tt[base + j] = 1;
    return true;
}

/* Row t (BooleanTable order) as a value word: bit i set = variable i True. */
static uint32_t row_bits(uint64_t t, size_t nv) {
    uint32_t b = 0;
    for (size_t i = 0; i < nv; i++)
        if (((t >> (nv - 1 - i)) & 1) == 0) b |= UINT32_C(1) << i;
    return b;
}

static bool implicant_covers(Implicant p, uint32_t m) { return ((m ^ p.val) & p.care) == 0; }

/* Exact minimum cover by branch and bound: pick the first uncovered minterm
 * and try every prime implicant covering it.  The cost is (number of terms,
 * then number of literals). */
typedef struct {
    const Implicant* pi; size_t npi;
    const uint32_t* mt; size_t nmt;
    size_t* best; size_t nbest; size_t best_lits;
    size_t* cur; size_t ncur;
    uint8_t* covered;
    long budget;
} CoverSearch;

static size_t popcount32(uint32_t x) { size_t c = 0; while (x) { x &= x - 1; c++; } return c; }

static void cover_search(CoverSearch* s, size_t lits) {
    if (--s->budget < 0) return;
    size_t first = s->nmt;
    for (size_t i = 0; i < s->nmt; i++) if (!s->covered[i]) { first = i; break; }
    if (first == s->nmt) {
        if (s->ncur < s->nbest || (s->ncur == s->nbest && lits < s->best_lits)) {
            memcpy(s->best, s->cur, sizeof(size_t) * s->ncur);
            s->nbest = s->ncur; s->best_lits = lits;
        }
        return;
    }
    if (s->ncur + 1 > s->nbest) return;        /* cannot beat the incumbent */
    for (size_t p = 0; p < s->npi; p++) {
        if (!implicant_covers(s->pi[p], s->mt[first])) continue;
        uint8_t* saved = malloc(s->nmt);
        memcpy(saved, s->covered, s->nmt);
        for (size_t i = 0; i < s->nmt; i++)
            if (implicant_covers(s->pi[p], s->mt[i])) s->covered[i] = 1;
        s->cur[s->ncur++] = p;
        cover_search(s, lits + popcount32(s->pi[p].care));
        s->ncur--;
        memcpy(s->covered, saved, s->nmt);
        free(saved);
    }
}

/* BooleanMinimize[expr] gives a minimal disjunctive normal form of the
 * Boolean expression expr (fewest terms, then fewest literals) by
 * Quine-McCluskey prime implicants and an exact set cover (a greedy cover
 * past a search budget).  BooleanMinimize[expr, "DNF"] is the same. */
Expr* builtin_booleanminimize(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) {
        mth_message("BooleanMinimize", "argt",
                    "BooleanMinimize called with %zu arguments; 1 or 2 arguments are expected.", argc);
        return NULL;
    }
    if (argc == 2) {
        Expr* f = res->data.function.args[1];
        if (!(f->type == EXPR_STRING && strcmp(f->data.string, "DNF") == 0)) return NULL;
    }
    Expr* e = res->data.function.args[0];
    VarSet vs = { NULL, 0, 0 };
    collect_vars(e, &vs);
    if (vs.n > 1) qsort(vs.v, vs.n, sizeof(Expr*), cmp_expr_ptr);
    if (vs.n > 16) { free(vs.v); return NULL; }
    size_t nv = vs.n;
    size_t rows = (size_t)1 << nv;
    uint8_t* tt = calloc(rows, 1);
    if (!bp_table(e, &vs, visit_collect, tt)) { free(tt); free(vs.v); return NULL; }

    /* Minterms as value words. */
    size_t nmt = 0;
    uint32_t* mt = malloc(sizeof(uint32_t) * rows);
    for (size_t t = 0; t < rows; t++) if (tt[t]) mt[nmt++] = row_bits(t, nv);
    free(tt);
    if (nmt == 0) { free(mt); free(vs.v); return expr_new_symbol(SYM_False); }
    if (nmt == rows) { free(mt); free(vs.v); return expr_new_symbol(SYM_True); }

    /* Quine-McCluskey: merge implicants differing in one cared-for variable
     * until no merge applies; the unmerged ones are the prime implicants. */
    uint32_t full = nv == 32 ? ~UINT32_C(0) : ((UINT32_C(1) << nv) - 1);
    size_t ncur = nmt, cap = nmt;
    Implicant* cur = malloc(sizeof(Implicant) * cap);
    for (size_t i = 0; i < nmt; i++) { cur[i].care = full; cur[i].val = mt[i]; }
    Implicant* primes = NULL; size_t npi = 0, pcap = 0;
    while (ncur > 0) {
        uint8_t* used = calloc(ncur, 1);
        Implicant* next = NULL; size_t nnext = 0, ncap = 0;
        for (size_t i = 0; i < ncur; i++)
            for (size_t j = i + 1; j < ncur; j++) {
                if (cur[i].care != cur[j].care) continue;
                uint32_t d = (cur[i].val ^ cur[j].val) & cur[i].care;
                if (d == 0 || (d & (d - 1))) continue;
                used[i] = used[j] = 1;
                Implicant m = { cur[i].care & ~d, cur[i].val & ~d & cur[i].care };
                bool dup = false;
                for (size_t k = 0; k < nnext; k++)
                    if (next[k].care == m.care && next[k].val == m.val) { dup = true; break; }
                if (dup) continue;
                if (nnext == ncap) { ncap = ncap ? 2 * ncap : 16; next = realloc(next, sizeof(Implicant) * ncap); }
                next[nnext++] = m;
            }
        for (size_t i = 0; i < ncur; i++) if (!used[i]) {
            if (npi == pcap) { pcap = pcap ? 2 * pcap : 16; primes = realloc(primes, sizeof(Implicant) * pcap); }
            primes[npi++] = cur[i];
        }
        free(used); free(cur);
        cur = next; ncur = nnext;
    }
    free(cur);

    /* Cover: a greedy incumbent first (bounds the exact search), then branch
     * and bound under a node budget. */
    size_t* best = malloc(sizeof(size_t) * (nmt + 1));
    size_t* curp = malloc(sizeof(size_t) * (nmt + 1));
    uint8_t* covered = calloc(nmt, 1);
    size_t nbest = 0, best_lits = 0, left = nmt;
    while (left > 0) {
        size_t bp = 0, bc = 0;
        for (size_t p = 0; p < npi; p++) {
            size_t c = 0;
            for (size_t i = 0; i < nmt; i++)
                if (!covered[i] && implicant_covers(primes[p], mt[i])) c++;
            if (c > bc) { bc = c; bp = p; }
        }
        for (size_t i = 0; i < nmt; i++)
            if (!covered[i] && implicant_covers(primes[bp], mt[i])) { covered[i] = 1; left--; }
        best[nbest++] = bp;
        best_lits += popcount32(primes[bp].care);
    }
    memset(covered, 0, nmt);
    CoverSearch s = { primes, npi, mt, nmt, best, nbest, best_lits, curp, 0, covered, 200000 };
    cover_search(&s, 0);
    nbest = s.nbest;

    /* Emit Or[And[literals...]...] in variable order, terms sorted by their
     * implicant so the output is deterministic. */
    for (size_t a = 0; a < nbest; a++)
        for (size_t b = a + 1; b < nbest; b++) {
            Implicant pa = primes[best[a]], pb = primes[best[b]];
            bool swap = false;
            for (size_t i = 0; i < nv; i++) {
                uint32_t bit = UINT32_C(1) << i;
                int ka = (pa.care & bit) ? ((pa.val & bit) ? 0 : 1) : 2;
                int kb = (pb.care & bit) ? ((pb.val & bit) ? 0 : 1) : 2;
                if (ka != kb) { swap = kb < ka; break; }
            }
            if (swap) { size_t t = best[a]; best[a] = best[b]; best[b] = t; }
        }
    Expr** terms = malloc(sizeof(Expr*) * nbest);
    for (size_t k = 0; k < nbest; k++) {
        Implicant p = primes[best[k]];
        Expr** lits = malloc(sizeof(Expr*) * (nv ? nv : 1));
        size_t nl = 0;
        for (size_t i = 0; i < nv; i++) {
            uint32_t bit = UINT32_C(1) << i;
            if (!(p.care & bit)) continue;
            lits[nl++] = (p.val & bit) ? expr_copy(vs.v[i]) : mk_not(expr_copy(vs.v[i]));
        }
        if (nl == 1) terms[k] = lits[0];
        else terms[k] = expr_new_function(expr_new_symbol(SYM_And), lits, nl);
        free(lits);
    }
    Expr* r = nbest == 1 ? terms[0] : expr_new_function(expr_new_symbol(SYM_Or), terms, nbest);
    free(terms);
    free(best); free(curp); free(covered); free(primes); free(mt); free(vs.v);
    return r;
}

/* ---- registration ---------------------------------------------------------- */

void logic_init(void) {
    symtab_add_builtin("Nand", builtin_nand);
    symtab_add_builtin("Nor", builtin_nor);
    symtab_add_builtin("Xnor", builtin_xnor);
    symtab_add_builtin("TautologyQ", builtin_tautologyq);
    symtab_add_builtin("SatisfiableQ", builtin_satisfiableq);
    symtab_add_builtin("BooleanTable", builtin_booleantable);
    symtab_add_builtin("BooleanMinimize", builtin_booleanminimize);

    symtab_get_def("Nand")->attributes |= ATTR_ORDERLESS | ATTR_PROTECTED;
    symtab_get_def("Nor")->attributes |= ATTR_ORDERLESS | ATTR_PROTECTED;
    symtab_get_def("Xnor")->attributes |= ATTR_ORDERLESS | ATTR_PROTECTED;
    symtab_get_def("TautologyQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("SatisfiableQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("BooleanTable")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_get_def("BooleanMinimize")->attributes |= ATTR_PROTECTED;

    symtab_set_docstring("Nand",
        "Nand[e1, e2, ...]\n\tis the logical NAND function, Not[And[e1, e2, ...]]: True if any ei is\n"
        "\tFalse, False if all are True. True arguments drop; Nand[e] is !e; Nand[] is False.");
    symtab_set_docstring("Nor",
        "Nor[e1, e2, ...]\n\tis the logical NOR function, Not[Or[e1, e2, ...]]: False if any ei is\n"
        "\tTrue, True if all are False. False arguments drop; Nor[e] is !e; Nor[] is True.");
    symtab_set_docstring("Xnor",
        "Xnor[e1, e2, ...]\n\tis the logical XNOR function, Not[Xor[e1, e2, ...]]: True when an even\n"
        "\tnumber of the ei are True. Literals fold; Xnor[e] is !e; Xnor[] is True.");
    symtab_set_docstring("TautologyQ",
        "TautologyQ[bf]\n\tgives True if the Boolean expression bf is True for every assignment of\n"
        "\tTrue/False to its Boolean variables, and False otherwise.\n"
        "TautologyQ[bf, {a1, a2, ...}]\n\tuses the variables ai; any other part makes the answer False.\n"
        "\tDecided by a bit-parallel truth table (up to 28 variables).");
    symtab_set_docstring("SatisfiableQ",
        "SatisfiableQ[bf]\n\tgives True if some assignment of True/False to the Boolean variables of bf\n"
        "\tmakes it True, and False otherwise.\n"
        "SatisfiableQ[bf, {a1, a2, ...}]\n\tuses the variables ai. Up to 28 variables.");
    symtab_set_docstring("BooleanTable",
        "BooleanTable[expr, {a1, ..., an}]\n\tgives the list of values of expr for the 2^n assignments of\n"
        "\tTrue/False to the ai, in the order of Tuples[{True, False}, n].\n"
        "BooleanTable[expr]\n\tuses the Boolean variables of expr in canonical order. HoldAll.");
    symtab_set_docstring("BooleanMinimize",
        "BooleanMinimize[expr]\n\tgives a minimal disjunctive normal form of the Boolean expression expr\n"
        "\t(fewest terms, then fewest literals): True or False for a constant function.\n"
        "BooleanMinimize[expr, \"DNF\"]\n\tis the same. Up to 16 Boolean variables.");
}
