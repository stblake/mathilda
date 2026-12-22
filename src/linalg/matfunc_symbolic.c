/*
 * matfunc_symbolic.c -- matrix functions of SYMBOLIC matrices (issue #230).
 *
 * A matrix is symbolic when some entry is not a numeric quantity (it holds a
 * free symbol).  The machine and MPFR kernels cannot load one, and the exact
 * Jordan engine, handed MatrixExp[{{3/2, 3/10}, {3/5, -1/2}} t] whole, computed
 * the eigenvalues of the t-matrix -- Sqrt[47200 t^2] -- and took 19 s and 151k
 * leaves for a 4 x 4.  A machine matrix times t stayed unevaluated.  Here the
 * structure is read first, cheapest test first:
 *
 *   1. Reducible: under a symmetric permutation the matrix is block diagonal
 *      (the connected components of the graph i ~ j when m_ij or m_ji is
 *      nonzero).  f acts block by block, and each block goes back through the
 *      full dispatcher (mf_apply_matrix), so a numeric block takes the numeric
 *      kernels and a 1 x 1 block is f itself: MatrixExp[{{1. t, 0}, {0, 2. t}}]
 *      is {{E^(1. t), 0}, {0, E^(2. t)}}.
 *
 *   2. A common scalar: m = s B with s symbolic and B numeric -- every nonzero
 *      entry is a number times the same s (or, failing that, Cancel of its
 *      ratio to the first one is a number).  Then f(m) = g(B) for the scalar
 *      function g(x) = f(x s), whose derivatives are s^k f^(k)(x s), and the
 *      spectrum is B's, a numeric matrix:
 *        - machine B: mf_spectral (matfunc_machine.c) gives f(B) = sum
 *          f^(k)(mu_c) C_{c,k} with numeric C; the answer is that sum with g.
 *          For a real B a complex-conjugate pair a +- i b is written in real
 *          form, 2 Re(C e^((a+ib)s)) = E^(a s) (2 Re C Cos[b s] - 2 Im C
 *          Sin[b s]), so there is no imaginary rounding residue: MatrixExp[{{0.,
 *          t}, {-t, 0.}}] is {{1. Cos[1. t], 1. Sin[1. t]}, ...}.  A defective
 *          cluster gives the polynomial-in-s terms (t E^t);
 *        - exact B: the exact engine on B with g, so the eigenvalues are B's
 *          (E^((1/2 + Sqrt[59/2]/5) t)), and a resolvent RootSum is in B's
 *          characteristic polynomial, with E^(t #1) in its body;
 *        - MPFR B: the exact engine on B rationalised at B's precision, and
 *          the answer numericalised back to it.
 *
 *   3. Inexact entries and no common scalar ({{1.5, 0.3 t}, {0.6, -0.5}}):
 *      rationalise, take the exact route, numericalise.
 *
 *   4. Exact: a 2 x 2 by Sylvester's formula; otherwise the exact Jordan
 *      engine (matfunc_exact.c) on m itself.
 *
 * Memory: every intermediate is owned and freed here; inputs are borrowed.
 */

#include "matfunc_internal.h"
#include "linalg.h"
#include "numarray.h"
#include "ndarray.h"
#include "common.h"
#include "numeric.h"
#include "arithmetic.h"
#include "eval.h"
#include "expr.h"
#include "print.h"
#include "sym_names.h"
#include "message.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

#define MFS_U 1.1102230246251565e-16   /* unit roundoff 2^-53 */

/* ---- tiny builders ------------------------------------------------------- */

static Expr* mk1(const char* h, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(h), args, 1);
}
static Expr* mk2(const char* h, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(h), args, 2);
}

static bool mfs_head_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

static bool is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static const Expr* at(const Expr* m, int i, int j) {
    return m->data.function.args[i]->data.function.args[j];
}

static bool is_square(const Expr* e, int n) {
    if (!mfs_head_is(e, SYM_List) || (int)e->data.function.arg_count != n) return false;
    for (int i = 0; i < n; i++) {
        const Expr* r = e->data.function.args[i];
        if (!mfs_head_is(r, SYM_List) || (int)r->data.function.arg_count != n) return false;
    }
    return true;
}

/* A packed / NDArray result as a plain List-of-Lists (owned in, owned out). */
static Expr* as_nested_list(Expr* r) {
    if (r && is_ndarray(r)) {
        Expr* l = ndarray_to_nested_list(r);
        expr_free(r);
        return l;
    }
    return r;
}

/* An n x n List-of-Lists from a row-major array of owned entries (adopted). */
static Expr* matrix_from_cells(Expr** cells, int n) {
    Expr** rows = (Expr**)malloc(sizeof(Expr*) * (size_t)n);
    for (int i = 0; i < n; i++)
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), cells + (size_t)i * (size_t)n, (size_t)n);
    Expr* m = expr_new_function(expr_new_symbol(SYM_List), rows, (size_t)n);
    free(rows);
    return m;
}

/* Does `e` contain an infinity or Indeterminate (f undefined there)? */
static bool has_singular(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_ComplexInfinity || e->data.symbol.name == SYM_Indeterminate
            || e->data.symbol.name == SYM_Infinity;
    if (e->type != EXPR_FUNCTION) return false;
    if (mfs_head_is(e, SYM_DirectedInfinity)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_singular(e->data.function.args[i])) return true;
    return false;
}

bool mf_matrix_is_symbolic(const Expr* m, int n) {
    if (!is_square(m, n)) return false;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (!expr_is_numeric_quantity(at(m, i, j))) return true;
    return false;
}

/* ===================================================================== *
 *  1. Block-diagonal reduction                                          *
 * ===================================================================== */

static int uf_find(int* p, int i) { while (p[i] != i) { p[i] = p[p[i]]; i = p[i]; } return i; }

/* *done = true when the matrix is reducible (the return value is then the
 * answer, or NULL when a block failed); false when it is irreducible. */
static Expr* try_blocks(const Expr* m, int n, const Expr* f, MfxKind kind, const char* head, bool* done) {
    *done = false;
    if (n < 2) return NULL;
    int* p = (int*)malloc(sizeof(int) * (size_t)n);
    for (int i = 0; i < n; i++) p[i] = i;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            if (i == j || expr_is_numeric_zero(at(m, i, j))) continue;
            int a = uf_find(p, i), b = uf_find(p, j);
            if (a != b) p[a > b ? a : b] = a < b ? a : b;
        }
    int ncomp = 0;
    for (int i = 0; i < n; i++) if (uf_find(p, i) == i) ncomp++;
    if (ncomp < 2) { free(p); return NULL; }
    *done = true;

    Expr** cells = (Expr**)calloc((size_t)n * (size_t)n, sizeof(Expr*));
    int* idx = (int*)malloc(sizeof(int) * (size_t)n);
    bool ok = true;
    for (int root = 0; root < n && ok; root++) {
        if (uf_find(p, root) != root) continue;
        int k = 0;
        for (int i = 0; i < n; i++) if (uf_find(p, i) == root) idx[k++] = i;
        Expr** sc = (Expr**)malloc(sizeof(Expr*) * (size_t)k * (size_t)k);
        for (int a = 0; a < k; a++)
            for (int b = 0; b < k; b++) sc[(size_t)a * (size_t)k + (size_t)b] = expr_copy((Expr*)at(m, idx[a], idx[b]));
        Expr* sub = matrix_from_cells(sc, k);
        free(sc);
        Expr* r = as_nested_list(mf_apply_matrix(sub, k, f, kind, head));
        expr_free(sub);
        if (!is_square(r, k)) { expr_free(r); ok = false; break; }
        for (int a = 0; a < k; a++)
            for (int b = 0; b < k; b++)
                cells[(size_t)idx[a] * (size_t)n + (size_t)idx[b]] = expr_copy((Expr*)at(r, a, b));
        expr_free(r);
    }
    Expr* result = NULL;
    if (ok) {
        for (size_t q = 0; q < (size_t)n * (size_t)n; q++) if (!cells[q]) cells[q] = expr_new_integer(0);
        result = matrix_from_cells(cells, n);
    } else {
        for (size_t q = 0; q < (size_t)n * (size_t)n; q++) expr_free(cells[q]);
    }
    free(cells); free(idx); free(p);
    return result;
}

/* ===================================================================== *
 *  2. A common symbolic scalar                                          *
 * ===================================================================== */

/* e = c r with c the product of e's numeric factors and r the rest (NULL
 * when e is numeric).  Both owned. */
static void split_factor(const Expr* e, Expr** c, Expr** r) {
    *c = NULL; *r = NULL;
    if (expr_is_numeric_quantity(e)) { *c = expr_copy((Expr*)e); return; }
    if (!mfs_head_is(e, SYM_Times)) { *c = expr_new_integer(1); *r = expr_copy((Expr*)e); return; }
    size_t na = e->data.function.arg_count;
    Expr** num = (Expr**)malloc(sizeof(Expr*) * na);
    Expr** sym = (Expr**)malloc(sizeof(Expr*) * na);
    size_t nn = 0, ns = 0;
    for (size_t i = 0; i < na; i++) {
        const Expr* a = e->data.function.args[i];
        if (expr_is_numeric_quantity(a)) num[nn++] = expr_copy((Expr*)a);
        else sym[ns++] = expr_copy((Expr*)a);
    }
    *c = nn == 0 ? expr_new_integer(1) : nn == 1 ? num[0]
       : eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), num, nn));
    *r = ns == 1 ? sym[0] : eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), sym, ns));
    free(num); free(sym);
}

/* m = s B with s symbolic and B numeric?  On success *B (owned, an n x n
 * List-of-Lists of numbers) and *s (owned). */
static bool scalar_split(const Expr* m, int n, Expr** Bout, Expr** sout) {
    *Bout = NULL; *sout = NULL;
    size_t nn = (size_t)n * (size_t)n;
    Expr** cells = (Expr**)calloc(nn, sizeof(Expr*));
    Expr* s = NULL;
    bool ok = true;
    /* structural pass: the same non-numeric factor everywhere */
    for (int i = 0; i < n && ok; i++)
        for (int j = 0; j < n && ok; j++) {
            const Expr* e = at(m, i, j);
            size_t q = (size_t)i * (size_t)n + (size_t)j;
            if (expr_is_numeric_zero(e)) { cells[q] = expr_copy((Expr*)e); continue; }
            Expr *c, *r;
            split_factor(e, &c, &r);
            if (!r || (s && !expr_eq(r, s))) { expr_free(c); expr_free(r); ok = false; break; }
            if (!s) s = r; else expr_free(r);
            cells[q] = c;
        }
    if (!ok && s) {
        /* the ratio pass: Cancel[e / s] numeric for every nonzero entry */
        ok = true;
        for (size_t q = 0; q < nn; q++) { expr_free(cells[q]); cells[q] = NULL; }
        for (int i = 0; i < n && ok; i++)
            for (int j = 0; j < n && ok; j++) {
                const Expr* e = at(m, i, j);
                size_t q = (size_t)i * (size_t)n + (size_t)j;
                if (expr_is_numeric_zero(e)) { cells[q] = expr_copy((Expr*)e); continue; }
                Expr* ratio = eval_and_free(mk1(SYM_Cancel, mk2(SYM_Times, expr_copy((Expr*)e),
                                                mk2(SYM_Power, expr_copy(s), expr_new_integer(-1)))));
                if (!expr_is_numeric_quantity(ratio)) { expr_free(ratio); ok = false; break; }
                cells[q] = ratio;
            }
    }
    if (!ok || !s) {
        for (size_t q = 0; q < nn; q++) expr_free(cells[q]);
        free(cells);
        expr_free(s);
        return false;
    }
    *Bout = matrix_from_cells(cells, n);
    free(cells);
    *sout = s;
    return true;
}

/* Function[{x}, f[x s]] with a private x, its body evaluated (so the exact
 * engine's resolvent and Jordan paths see E^(x t), not a held application). */
static Expr* scaled_function(const Expr* f, const Expr* s) {
    Expr* x = expr_new_symbol("MatrixFunction`Private`x");
    Expr* a[1] = { mk2(SYM_Times, expr_copy(x), expr_copy((Expr*)s)) };
    Expr* body = eval_and_free(expr_new_function(expr_copy((Expr*)f), a, 1));
    return mk2(SYM_Function, mk1(SYM_List, x), body);
}

/* ---- machine B: the spectral form ---------------------------------------- */

static Expr* real_num(double x) { return expr_new_real(x); }

static Expr* complex_num(double re, double im) {
    if (im == 0.0) return expr_new_real(re);
    return eval_and_free(mk2(SYM_Complex, expr_new_real(re), expr_new_real(im)));
}

/* mu s for mu = (mr, mi), evaluated, with no 0. parts: (0. + 1. I) t would
 * leave ComplexExpand[Sin[...]] as Sin[0. t] Cosh[1. t] + ...; I (1. t) is
 * I Sinh[1. t]. */
static Expr* mu_times(double mr, double mi, const Expr* s) {
    Expr* re = mr == 0.0 ? NULL : mk2(SYM_Times, real_num(mr), expr_copy((Expr*)s));
    Expr* im = mi == 0.0 ? NULL
             : expr_new_function(expr_new_symbol(SYM_Times),
                   (Expr*[]){ expr_new_symbol(SYM_I), real_num(mi), expr_copy((Expr*)s) }, 3);
    if (re && im) return eval_and_free(mk2(SYM_Plus, re, im));
    if (re) return eval_and_free(re);
    if (im) return eval_and_free(im);
    return eval_and_free(mk2(SYM_Times, real_num(0.0), expr_copy((Expr*)s)));
}

/* s^k (an evaluated Expr; 1 for k = 0). */
static Expr* s_pow(const Expr* s, int k) {
    if (k == 0) return expr_new_integer(1);
    if (k == 1) return expr_copy((Expr*)s);
    return eval_and_free(mk2(SYM_Power, expr_copy((Expr*)s), expr_new_integer(k)));
}

/* Is f one of the scalar functions with f(conj z) = conj f(z) everywhere, so
 * a real matrix's conjugate pair contributes 2 Re(C f(mu s))? */
static bool real_analytic(const Expr* f) {
    return is_sym(f, SYM_Exp) || is_sym(f, SYM_Sin) || is_sym(f, SYM_Cos)
        || is_sym(f, SYM_Sinh) || is_sym(f, SYM_Cosh);
}

static void msg_singular(const char* head, MfxKind kind, const Expr* f) {
    char* fs = expr_to_string((Expr*)f);
    if (kind == MFX_LOG)
        mth_message(head, "fnand", "The function %s is not analytic or defined at an eigenvalue of the matrix.", fs ? fs : "?");
    else if (kind == MFX_POWER)
        mth_message(head, "nosol", "Cannot compute the matrix power.");
    else
        mth_message(head, "nosol", "Cannot compute the matrix function for the function %s.", fs ? fs : "?");
    free(fs);
}

/* f(s B) from the spectral data of the machine matrix B.  *singular is set
 * when f is not defined at an eigenvalue (the message is the caller's). */
static Expr* spectral_build(const MfSpectral* S, bool real_in, const Expr* s, const Expr* f, bool* singular) {
    int n = S->n, nc = S->nc;
    size_t nn = (size_t)n * (size_t)n;
    bool is_exp = is_sym(f, SYM_Exp);
    *singular = false;

    /* For a real B: every cluster with Im mu > 0 must have a conjugate partner
     * of the same size; then the Im mu < 0 clusters are folded into it. */
    bool real_form = real_in && real_analytic(f);
    if (real_form) {
        int up = 0, down = 0;
        for (int c = 0; c < nc; c++) {
            double mi = S->mu[2 * c + 1];
            if (mi > 0.0) {
                up++;
                bool found = false;
                for (int d = 0; d < nc && !found; d++) {
                    if (S->mu[2 * d + 1] >= 0.0 || S->mult[d] != S->mult[c]) continue;
                    double dr = S->mu[2 * d] - S->mu[2 * c], di = S->mu[2 * d + 1] + mi;
                    if (hypot(dr, di) <= 1e-6 * hypot(S->mu[2 * c], mi) + 1e-12 * S->scale) found = true;
                }
                if (!found) real_form = false;
            } else if (mi < 0.0) down++;
        }
        if (up != down) real_form = false;
    }

    /* terms per entry */
    int cap = 0;
    for (int c = 0; c < nc; c++) cap += 2 * S->nk[c];
    Expr*** terms = (Expr***)malloc(sizeof(Expr**) * nn);
    int* nt = (int*)calloc(nn, sizeof(int));
    for (size_t q = 0; q < nn; q++) terms[q] = (Expr**)malloc(sizeof(Expr*) * (size_t)(cap > 0 ? cap : 1));

    Expr** dk = NULL;              /* cached derivative functions of f */
    int dcap = 0;
    bool ok = true;
    for (int c = 0; c < nc && ok; c++) {
        double mr = S->mu[2 * c], mi = S->mu[2 * c + 1];
        bool pair = real_form && mi > 0.0;
        bool real_eig = mi == 0.0;
        if (real_form && mi < 0.0) continue;          /* folded into its partner */
        for (int k = 0; k < S->nk[c] && ok; k++) {
            const double* Ck = S->C[c] + 2 * nn * (size_t)k;
            double cmax = 0.0;
            for (size_t q = 0; q < nn; q++) {
                double a = fabs(Ck[2 * q]) + fabs(Ck[2 * q + 1]);
                if (a > cmax) cmax = a;
            }
            if (cmax == 0.0) continue;
            double thr = 64.0 * (double)n * MFS_U * cmax;

            /* the value(s): v (complex form) or vre + I vim (real form) */
            Expr *v = NULL, *vre = NULL, *vim = NULL;
            Expr* sk = s_pow(s, k);
            if (is_exp) {
                if (pair) {
                    Expr* ea = mr == 0.0 ? expr_new_integer(1)
                             : eval_and_free(mk2(SYM_Power, expr_new_symbol(SYM_E), mk2(SYM_Times, real_num(mr), expr_copy((Expr*)s))));
                    Expr* bs = eval_and_free(mk2(SYM_Times, real_num(mi), expr_copy((Expr*)s)));
                    vre = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                              (Expr*[]){ expr_copy(sk), expr_copy(ea), mk1(SYM_Cos, expr_copy(bs)) }, 3));
                    vim = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                              (Expr*[]){ expr_copy(sk), ea, mk1(SYM_Sin, bs) }, 3));
                } else if (mr == 0.0 && mi == 0.0) {
                    v = expr_copy(sk);
                } else {
                    v = eval_and_free(mk2(SYM_Times, expr_copy(sk),
                            mk2(SYM_Power, expr_new_symbol(SYM_E), mk2(SYM_Times, complex_num(mr, mi), expr_copy((Expr*)s)))));
                }
            } else {
                if (k >= dcap) {
                    int ncap = k + 4;
                    dk = (Expr**)realloc(dk, sizeof(Expr*) * (size_t)ncap);
                    for (int q = dcap; q < ncap; q++) dk[q] = NULL;
                    dcap = ncap;
                }
                if (!dk[k]) dk[k] = mf_derivative_function(f, k);
                if (pair) {
                    /* f^(k)(A + I B) expanded with A, B real placeholders, then
                     * A -> a s, B -> b s: Sin[(0. + 1. I) t] would expand to
                     * Sin[0. t] Cosh[1. t] + ...; this gives I Sinh[1. t]. */
                    Expr* Av = expr_new_symbol("MatrixFunction`Private`A");
                    Expr* Bv = expr_new_symbol("MatrixFunction`Private`B");
                    Expr* z = mk2(SYM_Plus, expr_copy(Av), mk2(SYM_Times, expr_new_symbol(SYM_I), expr_copy(Bv)));
                    Expr* fz = eval_and_free(expr_new_function(expr_copy(dk[k]), (Expr*[]){ z }, 1));
                    Expr* w = eval_and_free(mk1(SYM_ComplexExpand, fz));
                    Expr* re = eval_and_free(mk1(SYM_ComplexExpand, mk1(SYM_Re, expr_copy(w))));
                    Expr* im = eval_and_free(mk1(SYM_ComplexExpand, mk1(SYM_Im, w)));
                    Expr* rules = mk2(SYM_List,
                        mk2(SYM_Rule, Av, mr == 0.0 ? expr_new_integer(0) : mk2(SYM_Times, real_num(mr), expr_copy((Expr*)s))),
                        mk2(SYM_Rule, Bv, mk2(SYM_Times, real_num(mi), expr_copy((Expr*)s))));
                    vre = eval_and_free(mk2(SYM_Times, expr_copy(sk), mk2(SYM_ReplaceAll, re, expr_copy(rules))));
                    vim = eval_and_free(mk2(SYM_Times, expr_copy(sk), mk2(SYM_ReplaceAll, im, rules)));
                } else {
                    Expr* a1[1] = { mu_times(mr, mi, s) };
                    mth_msg_suppress_push();
                    Expr* fv = eval_and_free(expr_new_function(expr_copy(dk[k]), a1, 1));
                    mth_msg_suppress_pop();
                    if (has_singular(fv)) { expr_free(fv); expr_free(sk); ok = false; *singular = true; break; }
                    v = eval_and_free(mk2(SYM_Times, expr_copy(sk), fv));
                }
            }
            expr_free(sk);

            for (size_t q = 0; q < nn; q++) {
                /* C is column-major: q = i + j n -> entry (i, j) */
                int i = (int)(q % (size_t)n), j = (int)(q / (size_t)n);
                size_t o = (size_t)i * (size_t)n + (size_t)j;          /* row-major output */
                double xr = Ck[2 * q], xi = Ck[2 * q + 1];
                if (fabs(xr) <= thr) xr = 0.0;
                if (fabs(xi) <= thr) xi = 0.0;
                if (pair) {
                    /* 2 Re((xr + i xi)(vre + i vim)) = 2 xr vre - 2 xi vim */
                    if (expr_is_numeric_zero(vre)) xr = 0.0;
                    if (expr_is_numeric_zero(vim)) xi = 0.0;
                    if (xr != 0.0)
                        terms[o][nt[o]++] = mk2(SYM_Times, real_num(2.0 * xr), expr_copy(vre));
                    if (xi != 0.0)
                        terms[o][nt[o]++] = mk2(SYM_Times, real_num(-2.0 * xi), expr_copy(vim));
                } else {
                    if (real_in && real_eig) xi = 0.0;              /* rounding residue */
                    if (xr == 0.0 && xi == 0.0) continue;
                    if (expr_is_numeric_zero(v)) continue;
                    terms[o][nt[o]++] = mk2(SYM_Times, complex_num(xr, xi), expr_copy(v));
                }
            }
            expr_free(v); expr_free(vre); expr_free(vim);
        }
    }
    for (int q = 0; q < dcap; q++) expr_free(dk[q]);
    free(dk);

    Expr* result = NULL;
    if (ok) {
        Expr** cells = (Expr**)malloc(sizeof(Expr*) * nn);
        for (size_t q = 0; q < nn; q++) {
            cells[q] = nt[q] == 0 ? expr_new_integer(0)
                     : nt[q] == 1 ? eval_and_free(terms[q][0])
                     : eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), terms[q], (size_t)nt[q]));
            nt[q] = 0;
        }
        result = matrix_from_cells(cells, n);
        free(cells);
    }
    for (size_t q = 0; q < nn; q++) {
        for (int t = 0; t < nt[q]; t++) expr_free(terms[q][t]);
        free(terms[q]);
    }
    free(terms); free(nt);
    return result;
}

/* Load a numeric n x n matrix as machine doubles (column-major); a matrix of
 * numeric constants (Sqrt[2] 1.) is numericalised first.  NULL on failure. */
static double* load_numeric(const Expr* B, int n, bool* cx) {
    Expr* nb = eval_and_free(mk1(SYM_N, expr_copy((Expr*)B)));
    double* buf = NULL;
    int r = 0, c = 0;
    for (int want = 0; want < 2; want++) {
        buf = NULL;
        if (na_load_matrix(nb, want == 1, true, &r, &c, &buf) && r == n && c == n) { *cx = want == 1; break; }
        free(buf); buf = NULL;
    }
    expr_free(nb);
    return buf;
}

/* ---- the exact engine at a precision -------------------------------------- */

/* f via the exact engine on the rationalised matrix, numericalised back to
 * `bits`.  The engine's answer may be symbolic in s; the numbers in it are
 * converted and E^u keeps its base. */
static Expr* exact_at_precision(const Expr* m, int n, const Expr* f, MfxKind kind, const char* head, long bits,
                                bool symbolic) {
    Expr* r = common_rationalize_input(m, bits);
    Expr* ex = symbolic ? mf_symbolic_apply(r, n, f, kind, head) : mf_exact_apply(r, n, f, kind, head);
    expr_free(r);
    if (!ex) return NULL;
    Expr* out = eval_and_free(common_numericalize_result(ex, bits));
    expr_free(ex);
    return out;
}

/* f(s B) for a numeric B. */
Expr* mf_scaled_apply(const Expr* B, int n, const Expr* s, const Expr* f, MfxKind kind, const char* head) {
    CommonInexactInfo info = common_scan_inexact(B);
    Expr* g = scaled_function(f, s);
    Expr* result = NULL;
    if (info.has_inexact && info.min_bits <= 53) {
        bool cx = false;
        double* A = load_numeric(B, n, &cx);
        if (A) {
            MfSpectral S;
            if (mf_spectral(A, n, cx, &S) == MF_OK) {
                bool singular = false;
                result = spectral_build(&S, !cx, s, f, &singular);
                mf_spectral_free(&S);
                if (singular) { msg_singular(head, kind, f); free(A); expr_free(g); return NULL; }
            }
            free(A);
        }
        /* no LAPACK or a failed self-check: the exact engine at machine precision */
        if (!result) result = exact_at_precision(B, n, g, kind, head, 53, false);
    } else if (info.has_inexact) {
        result = exact_at_precision(B, n, g, kind, head, info.min_bits, false);
    } else {
        result = mf_exact_apply(B, n, g, kind, head);
    }
    expr_free(g);
    return result;
}

/* ===================================================================== *
 *  4'. The general symbolic 2 x 2                                       *
 * ===================================================================== */

/* f(m) for an exact symbolic 2 x 2 by Sylvester's formula: with
 * delta = Sqrt[(a - d)^2 + 4 b c] (expanded) and lambda+- = (a + d +- delta)/2,
 *
 *     f(m) = f(lambda+) (m - lambda- I)/delta - f(lambda-) (m - lambda+ I)/delta,
 *
 * the reference's form ((a - d + Sqrt[a^2 + 4 b c - 2 a d + d^2]) E^(a/2 + d/2
 * + Sqrt[...]/2)/(2 Sqrt[...]) + ...).  The Jordan engine reached the same
 * answer through JordanDecomposition, an inverse and a Simplify of every
 * coefficient: 200 ms for {{a, b}, {c, d}}.  NULL (the Jordan engine decides)
 * when delta is identically zero -- a repeated eigenvalue -- or f is singular
 * at an eigenvalue. */
static Expr* sylvester_2x2(const Expr* m, const Expr* f) {
    const Expr *a = at(m, 0, 0), *b = at(m, 0, 1), *c = at(m, 1, 0), *d = at(m, 1, 1);
    Expr* disc = eval_and_free(mk1(SYM_Expand, mk2(SYM_Plus,
        mk2(SYM_Power, mk2(SYM_Plus, expr_copy((Expr*)a), mk2(SYM_Times, expr_new_integer(-1), expr_copy((Expr*)d))), expr_new_integer(2)),
        expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(4), expr_copy((Expr*)b), expr_copy((Expr*)c) }, 3))));
    if (expr_is_numeric_zero(disc)) { expr_free(disc); return NULL; }
    Expr* delta = eval_and_free(mk1(SYM_Sqrt, disc));
    Expr* half = eval_and_free(mk2(SYM_Rational, expr_new_integer(1), expr_new_integer(2)));
    Expr* lam[2];
    Expr* fv[2];
    bool ok = true;
    for (int k = 0; k < 2; k++) {
        Expr* sd = k == 0 ? expr_copy(delta) : mk2(SYM_Times, expr_new_integer(-1), expr_copy(delta));
        lam[k] = eval_and_free(mk1(SYM_Expand, mk2(SYM_Times, expr_copy(half),
                     expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_copy((Expr*)a), expr_copy((Expr*)d), sd }, 3))));
        mth_msg_suppress_push();
        fv[k] = eval_and_free(expr_new_function(expr_copy((Expr*)f), (Expr*[]){ expr_copy(lam[k]) }, 1));
        mth_msg_suppress_pop();
        if (has_singular(fv[k])) ok = false;
    }
    Expr* result = NULL;
    if (ok) {
        Expr* cells[4];
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++) {
                Expr* parts[2];
                for (int k = 0; k < 2; k++) {
                    /* +- (m - lambda_other I)_ij / delta */
                    Expr* e = expr_copy((Expr*)at(m, i, j));
                    if (i == j) e = mk2(SYM_Plus, e, mk2(SYM_Times, expr_new_integer(-1), expr_copy(lam[1 - k])));
                    Expr* coef = eval_and_free(mk2(SYM_Times, mk1(SYM_Together, e),
                                     mk2(SYM_Power, expr_copy(delta), expr_new_integer(-1))));
                    if (k == 1) coef = eval_and_free(mk2(SYM_Times, expr_new_integer(-1), coef));
                    parts[k] = mk2(SYM_Times, coef, expr_copy(fv[k]));
                }
                cells[i * 2 + j] = eval_and_free(mk2(SYM_Plus, parts[0], parts[1]));
            }
        result = matrix_from_cells(cells, 2);
    }
    for (int k = 0; k < 2; k++) { expr_free(lam[k]); expr_free(fv[k]); }
    expr_free(delta); expr_free(half);
    return result;
}

/* ===================================================================== *
 *  The dispatcher                                                       *
 * ===================================================================== */

Expr* mf_symbolic_apply(const Expr* m, int n, const Expr* f, MfxKind kind, const char* head) {
    if (!is_square(m, n)) return NULL;
    if (n == 1) {
        Expr* a[1] = { expr_copy((Expr*)at(m, 0, 0)) };
        Expr* v = eval_and_free(expr_new_function(expr_copy((Expr*)f), a, 1));
        if (has_singular(v)) { expr_free(v); msg_singular(head, kind, f); return NULL; }
        Expr* row = mk1(SYM_List, v);
        return mk1(SYM_List, row);
    }

    bool reducible = false;
    Expr* r = try_blocks(m, n, f, kind, head, &reducible);
    if (reducible) return r;

    Expr *B = NULL, *s = NULL;
    if (scalar_split(m, n, &B, &s)) {
        r = mf_scaled_apply(B, n, s, f, kind, head);
        expr_free(B); expr_free(s);
        return r;
    }

    CommonInexactInfo info = common_scan_inexact(m);
    if (info.has_inexact)
        return exact_at_precision(m, n, f, kind, head, info.min_bits <= 53 ? 53 : info.min_bits, true);
    if (n == 2 && kind != MFX_LOG) {
        r = sylvester_2x2(m, f);
        if (r) return r;
    }
    return mf_exact_apply(m, n, f, kind, head);
}
