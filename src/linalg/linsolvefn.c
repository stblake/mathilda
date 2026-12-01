/* Mathilda -- LinearSolveFunction (see linsolvefn.h for the contract).
 *
 * The factor cache is a small fixed array searched linearly by key (it holds a
 * handful of entries), evicting the least recently used. A machine matrix is
 * factored once at construction (SpFactor: UMFPACK / CHOLMOD / LAPACK, see
 * src/sparse/sparse_la_factor.c); each application loads the right-hand side,
 * runs the triangular solves, and builds a packed answer.  An
 * arbitrary-precision matrix is factored once at its own precision (an MPFR
 * LU, ludecomp_mpfr.c) and each application is two triangular solves.  A
 * singular symbolic matrix keeps its LUDecomposition (the reference's
 * construction, ::sing included) and each application substitutes through
 * it, dividing by the zero pivots as the reference does (ComplexInfinity /
 * Indeterminate with ::infy / ::indet).
 */
#include "linsolvefn.h"
#include "ludecomp_internal.h"
#include "sparse/sparse_la.h"
#include "sparse/sparse_internal.h"
#include "numarray.h"
#include "common.h"
#include "sym_names.h"
#include "symtab.h"
#include "eval.h"
#include "message.h"
#include "core.h"   /* tc_deadline_passed */
#include "print.h"
#include "parse.h"   /* parse_expression: the condition-number template */
#include "attr.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* ---- the factor cache ---------------------------------------------------- */

#define LSF_CACHE 8

typedef struct {
    int64_t key;
    SpFactor* f;      /* machine factor, or NULL */
    MpfrLU* mp;       /* arbitrary-precision factor, or NULL */
    Expr* lu;         /* symbolic LUDecomposition {lu, perm, c}, or NULL */
    Expr* m;          /* the matrix factored: an object whose matrix was
                       * replaced (f /. m -> m2) keeps its key, and must not
                       * be solved with the old factor */
    uint64_t used;
} CacheEnt;

static CacheEnt g_cache[LSF_CACHE];
static uint64_t g_tick = 0;
static int64_t g_next_key = 1;
static bool g_atexit = false;

void linsolvefn_cache_clear(void) {
    for (int i = 0; i < LSF_CACHE; i++) {
        spf_free(g_cache[i].f);
        mpfr_lu_free(g_cache[i].mp);
        expr_free(g_cache[i].lu);
        expr_free(g_cache[i].m);
        g_cache[i].m = NULL;
        g_cache[i].f = NULL;
        g_cache[i].mp = NULL;
        g_cache[i].lu = NULL;
        g_cache[i].key = 0;
    }
}

static bool ent_live(const CacheEnt* e) { return e->f || e->mp || e->lu; }

static CacheEnt* cache_get(int64_t key, const Expr* m) {
    for (int i = 0; i < LSF_CACHE; i++)
        if (ent_live(&g_cache[i]) && g_cache[i].key == key &&
            g_cache[i].m && expr_eq(g_cache[i].m, m)) {
            g_cache[i].used = ++g_tick;
            return &g_cache[i];
        }
    return NULL;
}

/* Store a factor (exactly one of f / mp / lu non-NULL; owned), evicting the
 * least recently used entry. */
static void cache_put(int64_t key, const Expr* m, SpFactor* f, MpfrLU* mp, Expr* lu) {
    if (!g_atexit) { atexit(linsolvefn_cache_clear); g_atexit = true; }
    int victim = 0;
    for (int i = 0; i < LSF_CACHE; i++) {
        if (!ent_live(&g_cache[i])) { victim = i; break; }
        if (g_cache[i].used < g_cache[victim].used) victim = i;
    }
    spf_free(g_cache[victim].f);
    mpfr_lu_free(g_cache[victim].mp);
    expr_free(g_cache[victim].lu);
    expr_free(g_cache[victim].m);
    g_cache[victim].m = expr_copy((Expr*)m);
    g_cache[victim].key = key;
    g_cache[victim].f = f;
    g_cache[victim].mp = mp;
    g_cache[victim].lu = lu;
    g_cache[victim].used = ++g_tick;
}

/* ---- helpers ------------------------------------------------------------- */

static bool is_str(const Expr* e, const char* s) {
    return e && e->type == EXPR_STRING && strcmp(e->data.string, s) == 0;
}
static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}
static bool is_rule(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
           e->data.function.head->type == EXPR_SYMBOL &&
           (e->data.function.head->data.symbol.name == SYM_Rule ||
            e->data.function.head->data.symbol.name == SYM_RuleDelayed);
}
static void msg_with_expr(const char* head, const char* tag, const char* fmt, const Expr* e) {
    char* s = expr_to_string((Expr*)e);
    mth_message(head, tag, fmt, s ? s : "");
    free(s);
}

/* The matrix's shape, or false when m is not a matrix. */
static bool mat_dims(const Expr* m, int64_t* r, int64_t* c) {
    if (m->type == EXPR_SPARSE) {
        const SparseArray* sa = sp_of(m);
        if (sa->rank != 2) return false;
        *r = sa->dims[0];
        *c = sa->dims[1];
        return *r > 0 && *c > 0;
    }
    if (m->type == EXPR_NDARRAY) {
        if (m->data.ndarray.rank != 2) return false;
        *r = m->data.ndarray.dims[0];
        *c = m->data.ndarray.dims[1];
        return *r > 0 && *c > 0;
    }
    if (!is_list(m) || m->data.function.arg_count == 0) return false;
    size_t rows = m->data.function.arg_count;
    const Expr* r0 = m->data.function.args[0];
    if (r0->type == EXPR_NDARRAY) {
        if (r0->data.ndarray.rank != 1) return false;
        *c = r0->data.ndarray.dims[0];
    } else {
        if (!is_list(r0) || r0->data.function.arg_count == 0) return false;
        *c = (int64_t)r0->data.function.arg_count;
    }
    for (size_t i = 1; i < rows; i++) {
        const Expr* ri = m->data.function.args[i];
        int64_t ci = ri->type == EXPR_NDARRAY && ri->data.ndarray.rank == 1 ? ri->data.ndarray.dims[0]
                   : is_list(ri) ? (int64_t)ri->data.function.arg_count : -1;
        if (ci != *c) return false;
    }
    *r = (int64_t)rows;
    return true;
}

/* A machine view of m when its entries are machine numbers. */
static bool machine_view(const Expr* m, SpMat* A) {
    if (m->type == EXPR_SPARSE) return spla_view(sp_of(m), false, A);
    if (m->type != EXPR_NDARRAY) {
        CommonInexactInfo inf = common_scan_inexact(m);
        if (!inf.has_inexact || inf.min_bits > 53) return false;
    }
    return spla_from_dense(m, A);
}

/* Only Method -> Automatic / "Multifrontal" / "Cholesky" factor at
 * construction; any other option set solves afresh on application. */
static bool opts_factorable(Expr* const* opts, size_t n, SpfWant* want) {
    *want = SPF_WANT_AUTO;
    for (size_t i = 0; i < n; i++) {
        const Expr* r = opts[i];
        if (!is_rule(r)) return false;
        const Expr* l = r->data.function.args[0];
        const Expr* v = r->data.function.args[1];
        if (l->type != EXPR_SYMBOL || l->data.symbol.name != SYM_Method) return false;
        if (v->type == EXPR_SYMBOL && strcmp(v->data.symbol.name, "Automatic") == 0) continue;
        if (is_str(v, "Multifrontal")) { *want = SPF_WANT_LU; continue; }
        if (is_str(v, "Cholesky")) { *want = SPF_WANT_CHOL; continue; }
        return false;
    }
    return true;
}

static SpFactor* factor_of(const Expr* m, Expr* const* opts, size_t nopts, SpfStatus* st, bool* tried) {
    *tried = false;
    *st = SPF_FAILED;
    SpfWant want;
    if (!opts_factorable(opts, nopts, &want)) return NULL;
    SpMat A;
    if (!machine_view(m, &A)) return NULL;
    *tried = true;
    if (want == SPF_WANT_AUTO && A.n <= 128) want = SPF_WANT_DENSE;
    SpFactor* f = spf_factor(&A, want, st);
    spla_view_free(&A);
    return f;
}

/* An arbitrary-precision factor of a square matrix whose inexact entries are
 * all MPFR (no machine number), at their minimum precision.  NULL when the
 * matrix is not of that kind, has a non-numeric entry, or the options ask
 * for something other than the default method. */
static MpfrLU* mp_factor_of(const Expr* m, int64_t n, Expr* const* opts, size_t nopts,
                            bool* singular) {
    *singular = false;
    SpfWant want;
    if (!opts_factorable(opts, nopts, &want) || want != SPF_WANT_AUTO) return NULL;
    if (m->type != EXPR_FUNCTION || common_has_machine_real(m)) return NULL;
    CommonInexactInfo inf = common_scan_inexact(m);
    if (!inf.has_inexact || inf.min_bits <= 53) return NULL;
    return mpfr_lu_factor(m, (int)n, inf.min_bits, singular);
}

/* ---- construction ------------------------------------------------------- */

/* MatrixRank[m] < n for a matrix with no machine factor (exact, MPFR or
 * symbolic entries): the singularity test behind LinearSolve::sing1. */
static bool exact_rank_deficient(const Expr* m, int64_t n) {
    Expr* a[1] = { expr_copy((Expr*)m) };
    Expr* call = expr_new_function(expr_new_symbol("MatrixRank"), a, 1);
    Expr* r = evaluate(call);
    expr_free(call);
    bool def = r && r->type == EXPR_INTEGER && r->data.integer < n;
    expr_free(r);
    return def;
}

static Expr* mk_int(int64_t v) { return expr_new_integer(v); }

/* Evaluate and release a freshly built expression (evaluate borrows). */
static Expr* evaluate_owned(Expr* e) {
    Expr* r = evaluate(e);
    expr_free(e);
    return r;
}

/* True when some entry of m is not a number (MatrixQ[m, NumericQ] fails):
 * the reference factors such a matrix symbolically at construction. */
static bool has_symbolic_entry(const Expr* m) {
    Expr* a[2] = { expr_copy((Expr*)m), expr_new_symbol("NumericQ") };
    Expr* r = evaluate_owned(expr_new_function(expr_new_symbol("MatrixQ"), a, 2));
    bool numeric = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    expr_free(r);
    return !numeric;
}

/* LUDecomposition[m] (Quiet when `quiet`: a re-factor after eviction must not
 * repeat construction's ::sing), or NULL unless it answers {lu, perm, c}. */
static Expr* symbolic_lu(const Expr* m, bool quiet) {
    Expr* a[1] = { expr_copy((Expr*)m) };
    Expr* call = expr_new_function(expr_new_symbol("LUDecomposition"), a, 1);
    if (quiet) {
        Expr* q[1] = { call };
        call = expr_new_function(expr_new_symbol("Quiet"), q, 1);
    }
    Expr* r = evaluate_owned(call);
    if (!is_list(r) || r->data.function.arg_count != 3 || !is_list(r->data.function.args[0]) ||
        !is_list(r->data.function.args[1])) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* x with P.L.U x == b, by forward and back substitution through the
 * evaluator: entries are symbolic, and a zero pivot divides by zero exactly
 * as the reference's LinearSolveFunction does. NULL unless b is a vector of
 * length n matching the factor. */
static Expr* symbolic_lu_solve(const Expr* fac, const Expr* b, int64_t n) {
    const Expr* lu = fac->data.function.args[0];
    const Expr* pm = fac->data.function.args[1];
    if (!is_list(b) || (int64_t)b->data.function.arg_count != n ||
        (int64_t)lu->data.function.arg_count != n || (int64_t)pm->data.function.arg_count != n)
        return NULL;
    for (int64_t i = 0; i < n; i++) {
        const Expr* row = lu->data.function.args[i];
        const Expr* pi = pm->data.function.args[i];
        if (!is_list(row) || (int64_t)row->data.function.arg_count != n || is_list(b->data.function.args[i]) ||
            pi->type != EXPR_INTEGER || pi->data.integer < 1 || pi->data.integer > n)
            return NULL;
    }
    Expr** x = calloc((size_t)n, sizeof(Expr*));
    Expr** t = malloc(sizeof(Expr*) * (size_t)(n + 1));
    if (!x || !t) { free(x); free(t); return NULL; }
#define LU_AT(i, j) (lu->data.function.args[i]->data.function.args[j])
    /* L y = P b (unit lower triangle), y held in x */
    for (int64_t i = 0; i < n; i++) {
        size_t k = 0;
        t[k++] = expr_copy(b->data.function.args[pm->data.function.args[i]->data.integer - 1]);
        for (int64_t j = 0; j < i; j++) {
            Expr* f3[3] = { expr_new_integer(-1), expr_copy(LU_AT(i, j)), expr_copy(x[j]) };
            t[k++] = expr_new_function(expr_new_symbol(SYM_Times), f3, 3);
        }
        x[i] = evaluate_owned(expr_new_function(expr_new_symbol(SYM_Plus), t, k));
    }
    /* U x = y */
    for (int64_t i = n - 1; i >= 0; i--) {
        size_t k = 0;
        t[k++] = x[i];
        for (int64_t j = i + 1; j < n; j++) {
            Expr* f3[3] = { expr_new_integer(-1), expr_copy(LU_AT(i, j)), expr_copy(x[j]) };
            t[k++] = expr_new_function(expr_new_symbol(SYM_Times), f3, 3);
        }
        Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), t, k);
        Expr* pw[2] = { expr_copy(LU_AT(i, i)), expr_new_integer(-1) };
        Expr* f2[2] = { sum, expr_new_function(expr_new_symbol(SYM_Power), pw, 2) };
        x[i] = evaluate_owned(expr_new_function(expr_new_symbol(SYM_Times), f2, 2));
    }
#undef LU_AT
    free(t);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), x, (size_t)n);
    free(x);
    return out;
}

static Expr* build_object(int64_t r, int64_t c, int64_t key, const Expr* m, Expr* const* opts, size_t nopts) {
    Expr* dims[2] = { mk_int(r), mk_int(c) };
    Expr* dl = expr_new_function(expr_new_symbol(SYM_List), dims, 2);
    Expr** oa = malloc(sizeof(Expr*) * (nopts ? nopts : 1));
    if (!oa) { expr_free(dl); return NULL; }
    for (size_t i = 0; i < nopts; i++) oa[i] = expr_copy(opts[i]);
    Expr* ol = expr_new_function(expr_new_symbol(SYM_List), oa, nopts);
    free(oa);
    Expr* data[3] = { mk_int(key), expr_copy((Expr*)m), ol };
    Expr* dat = expr_new_function(expr_new_symbol(SYM_List), data, 3);
    Expr* args[2] = { dl, dat };
    return expr_new_function(expr_new_symbol(SYM_LinearSolveFunction), args, 2);
}

Expr* linsolvefn_make(const Expr* call) {
    size_t n = call->data.function.arg_count;
    if (n < 1) return NULL;
    const Expr* m = call->data.function.args[0];
    Expr* const* opts = call->data.function.args + 1;
    size_t nopts = n - 1;
    for (size_t i = 0; i < nopts; i++)
        if (!is_rule(opts[i])) return NULL;
    int64_t r, c;
    if (!mat_dims(m, &r, &c)) return NULL;
    if (r != c) {
        msg_with_expr("LinearSolve", "sqmat1",
                      "The matrix %s is not square so a factorization will not be saved.", m);
        return build_object(r, c, 0, m, opts, nopts);
    }
    SpfStatus st;
    bool tried;
    SpFactor* f = factor_of(m, opts, nopts, &st, &tried);
    if (!f && !tried) {
        /* Arbitrary precision: the factor decides singularity at the
         * matrix's own precision.  (The exact-rank test below would hand an
         * MPFR matrix to a machine-precision rank -- a 256 x 256 Hilbert
         * matrix at 500 digits, condition number 1.8e389, was "singular".) */
        bool sing = false;
        MpfrLU* mp = mp_factor_of(m, r, opts, nopts, &sing);
        if (!mp && tc_deadline_passed()) return NULL;   /* stopped: no slower path */
        if (mp && !sing) {
            int64_t key = g_next_key++;
            cache_put(key, m, NULL, mp, NULL);
            return build_object(r, c, key, m, opts, nopts);
        }
        if (mp) {
            mpfr_lu_free(mp);
            msg_with_expr("LinearSolve", "sing1",
                          "The matrix %s is singular so a factorization will not be saved.", m);
            return build_object(r, c, 0, m, opts, nopts);
        }
    }
    if (!f) {
        if (tried && st == SPF_NOTPD) {
            msg_with_expr("LinearSolve", "npdef", "The matrix %s is not positive definite.", m);
            return expr_copy((Expr*)call);
        }
        bool singular = tried && st == SPF_SINGULAR;
        if (!tried && exact_rank_deficient(m, r))
            singular = true;          /* exact / MPFR / symbolic: the reference says so too */
        if (singular && !tried && has_symbolic_entry(m)) {
            /* a symbolic matrix: the reference factors it (LUDecomposition,
             * ::sing) instead of refusing (::sing1), and the function
             * substitutes through the factor (the sparse linear-algebra
             * oracle's case #968) */
            Expr* lu = symbolic_lu(m, false);
            if (lu) {
                int64_t key = g_next_key++;
                cache_put(key, m, NULL, NULL, lu);
                return build_object(r, c, key, m, opts, nopts);
            }
        }
        if (singular)
            msg_with_expr("LinearSolve", "sing1",
                          "The matrix %s is singular so a factorization will not be saved.", m);
        return build_object(r, c, 0, m, opts, nopts);
    }
    {
        if (spf_badly_conditioned(f))
            msg_with_expr("LinearSolve", "luc",
                          "Result for LinearSolve of badly conditioned matrix %s may contain significant numerical errors.",
                          m);
    }
    int64_t key = g_next_key++;
    cache_put(key, m, f, NULL, NULL);
    return build_object(r, c, key, m, opts, nopts);
}

/* ---- application -------------------------------------------------------- */

bool linsolvefn_is(const Expr* h) {
    if (!h || h->type != EXPR_FUNCTION || h->data.function.arg_count != 2) return false;
    if (h->data.function.head->type != EXPR_SYMBOL ||
        h->data.function.head->data.symbol.name != SYM_LinearSolveFunction) return false;
    const Expr* d = h->data.function.args[0];
    const Expr* dat = h->data.function.args[1];
    return is_list(d) && d->data.function.arg_count == 2 && is_list(dat) &&
           dat->data.function.arg_count == 3 && dat->data.function.args[0]->type == EXPR_INTEGER &&
           is_list(dat->data.function.args[2]);
}

/* The system a mode asks for, as a matrix expression built from m. */
static Expr* mode_matrix(const Expr* m, char mode) {
    const char* h = mode == 'T' ? "Transpose" : mode == 'C' ? "ConjugateTranspose" : "Conjugate";
    Expr* a[1] = { expr_copy((Expr*)m) };
    return evaluate_owned(expr_new_function(expr_new_symbol(h), a, 1));
}

/* The general path: LinearSolve[m', b, opts], evaluated. */
static Expr* solve_afresh(const Expr* m, char mode, const Expr* b, const Expr* ol) {
    size_t no = ol->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (2 + no));
    if (!a) return NULL;
    a[0] = mode == 'N' ? expr_copy((Expr*)m) : mode_matrix(m, mode);
    a[1] = expr_copy((Expr*)b);
    for (size_t i = 0; i < no; i++) a[2 + i] = expr_copy(ol->data.function.args[i]);
    Expr* call = expr_new_function(expr_new_symbol("LinearSolve"), a, 2 + no);
    free(a);
    Expr* r = evaluate_owned(call);
    if (r && r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
        strcmp(r->data.function.head->data.symbol.name, "LinearSolve") == 0) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* The 1-norm condition number ||m||_1 ||m^-1||_1 of a square matrix of
 * numbers that has no machine factor: an exact matrix (computed exactly, then
 * given as a machine number, the diagnostic's precision) or an
 * arbitrary-precision one (computed at its own precision, in MPFR).  Infinity
 * for a singular matrix (exact: Det is 0; inexact: Inverse declines).  NULL
 * for a matrix with a symbolic entry or a non-square one: no number to give. */
static Expr* condition_number_numeric(const Expr* m) {
    if (!is_list(m) || m->data.function.arg_count == 0 || has_symbolic_entry(m)) return NULL;
    size_t n = m->data.function.arg_count;
    for (size_t i = 0; i < n; i++)
        if (!is_list(m->data.function.args[i]) || m->data.function.args[i]->data.function.arg_count != n)
            return NULL;
    Expr* t = parse_expression(
        "Function[Module[{inv = Quiet[Inverse[#1]], k},"
        "  If[(Precision[#1] === Infinity && Det[#1] === 0) || !MatrixQ[inv, NumberQ],"
        "     Infinity,"
        "     k = Norm[#1, 1] Norm[inv, 1];"
        "     If[Precision[#1] === Infinity, N[k], k]]]]");
    if (!t) return NULL;
    Expr* a[1] = { expr_copy((Expr*)m) };
    Expr* r = evaluate_owned(expr_new_function(t, a, 1));
    bool ok = r && (r->type == EXPR_REAL ||
#ifdef USE_MPFR
                    r->type == EXPR_MPFR ||
#endif
                    (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_Infinity));
    if (!ok) { expr_free(r); return NULL; }
    return r;
}

static Expr* property(const Expr* head, const char* p, SpFactor* f) {
    const Expr* d = head->data.function.args[0];
    if (strcmp(p, "MatrixDimensions") == 0) return expr_copy((Expr*)d);
    if (strcmp(p, "Properties") == 0) {
        const char* names[] = { "ConditionNumber", "getL", "getPermutations", "getU",
                                "MatrixDimensions", "Properties" };
        Expr* a[6];
        for (int i = 0; i < 6; i++) a[i] = expr_new_string(names[i]);
        return expr_new_function(expr_new_symbol(SYM_List), a, 6);
    }
    if (strcmp(p, "ConditionNumber") == 0) {
        double rc = f ? spf_rcond(f) : -1.0;
        if (rc > 0.0) return expr_new_real(1.0 / rc);
        if (rc == 0.0) return expr_new_symbol("Infinity");
        /* no machine factor (an exact or arbitrary-precision matrix): from
         * the matrix the object carries */
        if (!f) {
            const Expr* dat = head->data.function.args[1];
            Expr* c = condition_number_numeric(dat->data.function.args[1]);
            if (c) return c;
        }
    }
    if (strcmp(p, "ConditionNumber") == 0 || strcmp(p, "getL") == 0 || strcmp(p, "getU") == 0 ||
        strcmp(p, "getPermutations") == 0) {
        Expr* a[1] = { expr_new_string("NotAvailable") };
        return expr_new_function(expr_new_symbol(SYM_Missing), a, 1);
    }
    return NULL;
}

Expr* linsolvefn_apply(const Expr* head, Expr* const* args, size_t nargs) {
    if (!linsolvefn_is(head) || nargs < 1 || nargs > 2) return NULL;
    const Expr* dat = head->data.function.args[1];
    int64_t key = dat->data.function.args[0]->data.integer;
    const Expr* m = dat->data.function.args[1];
    const Expr* ol = dat->data.function.args[2];
    int64_t rows = head->data.function.args[0]->data.function.args[0]->type == EXPR_INTEGER
                 ? head->data.function.args[0]->data.function.args[0]->data.integer : -1;

    CacheEnt* ent = key ? cache_get(key, m) : NULL;
    SpFactor* f = ent ? ent->f : NULL;
    MpfrLU* mp = ent ? ent->mp : NULL;
    const Expr* slu = ent ? ent->lu : NULL;
    if (key && !ent && has_symbolic_entry(m)) {
        /* evicted symbolic factor: factor again, quietly */
        Expr* lu = symbolic_lu(m, true);
        if (lu) { cache_put(key, m, NULL, NULL, lu); slu = lu; }
    } else if (key && !ent) {
        /* evicted: factor again from the matrix the object carries */
        SpfStatus st;
        bool tried;
        f = factor_of(m, ol->data.function.args, ol->data.function.arg_count, &st, &tried);
        if (f) cache_put(key, m, f, NULL, NULL);
        else if (!tried) {
            bool sing = false;
            mp = mp_factor_of(m, rows, ol->data.function.args, ol->data.function.arg_count, &sing);
            if (mp && sing) { mpfr_lu_free(mp); mp = NULL; }
            if (mp) cache_put(key, m, NULL, mp, NULL);
        }
    }

    const Expr* b = args[0];
    if (nargs == 1 && b->type == EXPR_STRING) return property(head, b->data.string, f);
    char mode = 'N';
    if (nargs == 2) {
        const Expr* s = args[1];
        if (is_str(s, "N")) mode = 'N';
        else if (is_str(s, "T")) mode = 'T';
        else if (is_str(s, "C")) mode = 'C';
        else if (is_str(s, "J")) mode = 'J';
        else {
            mth_message("LinearSolve", "notrhsm",
                        "Incorrect value of the second argument. Only the strings \"N\", \"T\", \"C\", or \"J\" are valid.");
            return NULL;
        }
    }

    /* the right-hand side's leading dimension must match */
    int64_t blen = -1;
    if (b->type == EXPR_SPARSE) blen = sp_of(b)->rank >= 1 ? sp_of(b)->dims[0] : -1;
    else if (b->type == EXPR_NDARRAY) blen = b->data.ndarray.dims[0];
    else if (is_list(b)) blen = (int64_t)b->data.function.arg_count;
    int64_t want = mode == 'N' || mode == 'J' ? rows
                 : head->data.function.args[0]->data.function.args[1]->data.integer;
    if (blen < 0) return NULL;
    if (blen != want) {
        mth_message("LinearSolveFunction", "lslc",
                    "Coefficient matrix and target vector(s) or matrix do not have the same dimensions.");
        return NULL;
    }

    if (slu) {
        /* held across the evaluation (which could, in principle, evict it) */
        Expr* fac = expr_copy((Expr*)slu);
        Expr* x = mode == 'N' ? symbolic_lu_solve(fac, b, rows) : NULL;
        expr_free(fac);
        return x ? x : solve_afresh(m, mode, b, ol);
    }
    if (mp) {
        /* The factor's precision is the answer's precision, so a right-hand
         * side that would lower it (a machine number, fewer MPFR bits) takes
         * the general path, as do the transposed / conjugated modes. */
        if (mode == 'N' && b->type == EXPR_FUNCTION && !common_has_machine_real(b)) {
            CommonInexactInfo ib = common_scan_inexact(b);
            if (!ib.has_inexact || ib.min_bits >= mpfr_lu_bits(mp)) {
                Expr* x = mpfr_lu_solve(mp, b);
                if (x) return x;
            }
        }
        return solve_afresh(m, mode, b, ol);
    }
    if (!f) return solve_afresh(m, mode, b, ol);

    /* a machine factor: load b (complex when either side is) */
    bool cplx = spf_cplx(f);
    int64_t n = spf_n(f);
    NDPresentation pres = na_result_presentation(b);
    Expr* dense = NULL;
    const Expr* src = b;
    if (b->type == EXPR_SPARSE) { dense = sp_normal(sp_of(b)); src = dense; }
    if (!src) return NULL;
    int vn = 0, br = 0, bc = 0;
    double* buf = NULL;
    bool is_mat = false;
    bool bcplx = cplx;
    if (!na_load_vector(src, bcplx, &vn, &buf)) {
        if (!bcplx && na_load_vector(src, true, &vn, &buf)) bcplx = true;
        else if (na_load_matrix(src, bcplx, true, &br, &bc, &buf)) is_mat = true;
        else if (!bcplx && na_load_matrix(src, true, true, &br, &bc, &buf)) { is_mat = true; bcplx = true; }
    }
    expr_free(dense);
    if (!buf) return solve_afresh(m, mode, b, ol);
    if (bcplx && !cplx) {
        /* a complex right-hand side on a real factor: solve the real and
         * imaginary parts separately */
        int64_t nr = is_mat ? bc : 1;
        double* re = malloc(sizeof(double) * (size_t)n * (size_t)nr);
        double* im = malloc(sizeof(double) * (size_t)n * (size_t)nr);
        if (!re || !im) { free(re); free(im); free(buf); return NULL; }
        for (int64_t k = 0; k < n * nr; k++) { re[k] = buf[2 * k]; im[k] = buf[2 * k + 1]; }
        bool tr = mode == 'T' || mode == 'C';
        bool ok = spf_solve(f, re, re, nr, tr) && spf_solve(f, im, im, nr, tr);
        for (int64_t k = 0; k < n * nr; k++) { buf[2 * k] = re[k]; buf[2 * k + 1] = im[k]; }
        free(re); free(im);
        Expr* out = ok ? (is_mat ? na_build_matrix_as(buf, (int)n, (int)nr, true, true, pres)
                                 : na_build_vector_as(buf, (int)n, true, pres)) : NULL;
        free(buf);
        return out;
    }
    int64_t nr = is_mat ? bc : 1;
    /* conjugate modes: conj(A) x = b  <=>  A conj(x) = conj(b) */
    bool conj = cplx && (mode == 'C' || mode == 'J');
    if (conj) for (int64_t k = 0; k < n * nr; k++) buf[2 * k + 1] = -buf[2 * k + 1];
    bool ok = spf_solve(f, buf, buf, nr, mode == 'T' || mode == 'C');
    if (conj) for (int64_t k = 0; k < n * nr; k++) buf[2 * k + 1] = -buf[2 * k + 1];
    Expr* out = ok ? (is_mat ? na_build_matrix_as(buf, (int)n, (int)nr, cplx, true, pres)
                             : na_build_vector_as(buf, (int)n, cplx, pres)) : NULL;
    free(buf);
    return out;
}

void linsolvefn_init(void) {
    SymbolDef* d = symtab_get_def("LinearSolveFunction");
    d->attributes |= ATTR_PROTECTED;
}
