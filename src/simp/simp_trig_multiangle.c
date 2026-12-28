/*
 * simp_trig_multiangle.c -- the multiple-angle canonical form of a rational
 * function of circular and hyperbolic functions.  See simp_trig_multiangle.h.
 *
 * ALGORITHM
 * ---------
 * 1. Kernels.  Walk the input for Sin/Cos/Tan/Cot/Sec/Csc[p] (circular),
 *    Sinh/.../Csch[p] (hyperbolic) and E^q.  An exponent q = A + I B (B the
 *    terms with an imaginary numeric coefficient) gives a hyperbolic argument A
 *    and a circular one B: E^q = (Cosh[A] + Sinh[A]) (Cos[B] + I Sin[B]).
 *
 * 2. The structure theorem.  The variables are the non-constant atoms of the
 *    arguments (symbols without the Constant attribute, and calls of heads that
 *    are not NumericFunction: t[1], f[y]).  rt_lattice_build (risch_tower.h)
 *    gives, per family, generators g_j -- Q-linearly independent modulo
 *    constants, so by Bronstein Cor. 9.3.1 their kernels are algebraically
 *    independent -- with every argument p_i = sum_j n_ij g_j + c_i, n_ij
 *    integers and c_i an exact constant.  Sin[2 t] and Sin[t] share g = t;
 *    Sin[x + y], Sin[x] and Sin[y] share {x, y}; Sin[x + Pi/3] is Sin[x] with
 *    the constant Pi/3.  An argument free of the variables is no kernel: its
 *    call is an opaque generator.
 *
 * 3. The ring.  s_j = Sin|Sinh[g_j], c_j = Cos|Cosh[g_j], I, Sqrt[k] for an
 *    integer k, and every other atom of the input (an independent generator)
 *    are the variables of an MPoly over Z.  Sin and Cos of n g_j come from the
 *    Chebyshev recurrences, of sum_j n_ij g_j + c_i by angle addition, with
 *    Cos[c_i], Sin[c_i] (Cosh, Sinh) evaluated and read as coefficients.  The
 *    relations c_j^2 = 1 - s_j^2 (circular), c_j^2 = 1 + s_j^2 (hyperbolic),
 *    I^2 = -1, Sqrt[k]^2 = k have pairwise coprime leading monomials -- a
 *    Groebner basis -- so reducing by them after every product is a canonical
 *    form.  The value is a fraction N/D: Tan, Sec, ... and negative powers put
 *    their polynomial in D (monomial denominators take the cheap lcm path).
 *
 * 4. Decision.  N reduced to 0 proves the input identically 0 (D is checked
 *    not to reduce to 0: a 0/0 is no zero).  Otherwise, on request, N/D is
 *    rendered back -- in multiple angles where that is smaller
 *    (trigrat_contract) -- and returned when strictly smaller than the input.
 *
 * Soundness: substituting the true values of the variables is a ring
 * homomorphism from the free ring onto the input's values, so a computed 0 is a
 * true 0 even if some generators were in fact dependent; independence only
 * buys completeness.
 *
 * Cost: the kernel arithmetic runs without the evaluator inside an
 * AbortProtect region, polling tc_deadline_passed after each operation (see
 * feedback on evaluator-free kernels); it is bounded by TMA_MAX_TERMS terms per
 * polynomial and TMA_MAX_MULT for a multiple.  The lattice and the rendering
 * call the evaluator, outside that region.
 */
#include "simp_trig_multiangle.h"

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gmp.h>

#include "attr.h"
#include "core.h"        /* tc_deadline_passed, tc_note_deadline */
#include "eval.h"
#include "expr.h"
#include "funcprog.h"    /* abort_protect_push/pop */
#include "symtab.h"
#include "sym_names.h"
#include "simp.h"        /* simp_default_complexity */
#include "trigrat.h"     /* trigrat_contract */
#include "poly/mpoly.h"
#include "calculus/risch_tower.h"   /* rt_lattice_build */

/* ------------------------------------------------------------------ */
/*  Bounds                                                            */
/* ------------------------------------------------------------------ */

#define TMA_MAX_TERMS   400000  /* terms of any one polynomial            */
#define TMA_MAX_MULT    256     /* |n_ij|: Sin[n g] by recurrence          */
#define TMA_MAX_POW     256     /* |e| of an integer power                 */
#define TMA_MAX_KERNEL_ARGS 64  /* distinct arguments per family           */
#define TMA_MAX_VARS    96      /* lattice variables                       */

/* ------------------------------------------------------------------ */
/*  Small predicates                                                  */
/* ------------------------------------------------------------------ */

static bool tma_head_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}

typedef enum { FAM_NONE = -1, FAM_CIRC = 0, FAM_HYP = 1 } TmaFam;
/* 0 Sin, 1 Cos, 2 Tan, 3 Cot, 4 Sec, 5 Csc */
static int tma_kernel_head(const Expr* e, TmaFam* fam) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1 ||
        e->data.function.head->type != EXPR_SYMBOL) return -1;
    const char* h = e->data.function.head->data.symbol.name;
    static const char* const* circ[6] = { &SYM_Sin, &SYM_Cos, &SYM_Tan, &SYM_Cot, &SYM_Sec, &SYM_Csc };
    static const char* const* hyp[6]  = { &SYM_Sinh, &SYM_Cosh, &SYM_Tanh, &SYM_Coth, &SYM_Sech, &SYM_Csch };
    for (int k = 0; k < 6; k++) {
        if (h == *circ[k]) { *fam = FAM_CIRC; return k; }
        if (h == *hyp[k])  { *fam = FAM_HYP;  return k; }
    }
    return -1;
}

static bool tma_is_exp(const Expr* e) {
    return tma_head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
           e->data.function.args[0]->type == EXPR_SYMBOL &&
           e->data.function.args[0]->data.symbol.name == SYM_E;
}

static bool tma_is_int(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT;
}

/* Integer, BigInt or Rational of those. */
static bool tma_is_rat(const Expr* e) {
    if (tma_is_int(e)) return true;
    return tma_head_is(e, SYM_Rational) && e->data.function.arg_count == 2 &&
           tma_is_int(e->data.function.args[0]) && tma_is_int(e->data.function.args[1]);
}

static bool tma_is_complex_rat(const Expr* e) {
    return tma_head_is(e, SYM_Complex) && e->data.function.arg_count == 2 &&
           tma_is_rat(e->data.function.args[0]) && tma_is_rat(e->data.function.args[1]);
}

/* Power[k, 1/2] or Power[k, -1/2], k an integer >= 2: *k, *neg. */
static bool tma_is_sqrt_int(const Expr* e, int64_t* k, bool* neg) {
    if (!tma_head_is(e, SYM_Power) || e->data.function.arg_count != 2) return false;
    const Expr* b = e->data.function.args[0];
    const Expr* x = e->data.function.args[1];
    if (b->type != EXPR_INTEGER || b->data.integer < 2 || b->data.integer > (INT64_C(1) << 30)) return false;
    if (!tma_head_is(x, SYM_Rational) || x->data.function.arg_count != 2) return false;
    const Expr* n = x->data.function.args[0];
    const Expr* d = x->data.function.args[1];
    if (n->type != EXPR_INTEGER || d->type != EXPR_INTEGER || d->data.integer != 2) return false;
    if (n->data.integer != 1 && n->data.integer != -1) return false;
    *k = b->data.integer;
    *neg = n->data.integer < 0;
    return true;
}

/* A number this stage cannot read exactly (Real, MPFR, Complex of those). */
static bool tma_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    if (tma_inexact(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (tma_inexact(e->data.function.args[i])) return true;
    return false;
}

/* ------------------------------------------------------------------ */
/*  Expression lists (hash-first membership)                          */
/* ------------------------------------------------------------------ */

typedef struct { Expr** e; uint64_t* h; size_t n, cap; } TmaList;

static long tma_list_find(const TmaList* L, const Expr* e, uint64_t h) {
    for (size_t i = 0; i < L->n; i++)
        if (L->h[i] == h && expr_eq(L->e[i], (Expr*)e)) return (long)i;
    return -1;
}

/* Index of e in L, appending a copy when absent. */
static long tma_list_add(TmaList* L, const Expr* e) {
    uint64_t h = expr_hash(e);
    long k = tma_list_find(L, e, h);
    if (k >= 0) return k;
    if (L->n == L->cap) {
        L->cap = L->cap ? 2 * L->cap : 16;
        L->e = realloc(L->e, L->cap * sizeof(Expr*));
        L->h = realloc(L->h, L->cap * sizeof(uint64_t));
    }
    L->e[L->n] = expr_copy((Expr*)e);
    L->h[L->n] = h;
    return (long)L->n++;
}

static void tma_list_free(TmaList* L) {
    for (size_t i = 0; i < L->n; i++) expr_free(L->e[i]);
    free(L->e); free(L->h);
    L->e = NULL; L->h = NULL; L->n = L->cap = 0;
}

/* ------------------------------------------------------------------ */
/*  State                                                             */
/* ------------------------------------------------------------------ */

typedef enum { RED_NONE, RED_CIRC, RED_HYP, RED_SQUARE } TmaRed;

typedef struct {
    TmaRed  red;
    int     partner;    /* RED_CIRC/RED_HYP: the s variable of this c */
    int64_t k;          /* RED_SQUARE: v^2 = k */
} TmaVarInfo;

typedef struct { MPoly* n; MPoly* d; } TFrac;   /* n/d, d unreduced, never 0 */

typedef struct {
    /* kernel arguments per family, and per argument its lattice data */
    TmaList  args[2];
    bool*    kern[2];      /* argument depends on the variables */
    int64_t** coord[2];    /* lattice row (length r[fam]) or NULL */
    Expr**   ccos[2];      /* evaluated Cos|Cosh[c_i] (NULL when c_i == 0) */
    Expr**   csin[2];      /* evaluated Sin|Sinh[c_i] */
    TFrac*   cs_val[2];    /* memo: Cos-ish value of argument i (n NULL = unset) */
    TFrac*   sn_val[2];
    /* lattice generators per family */
    size_t   r[2];
    Expr**   gen[2];
    int      base[2];      /* first MPoly variable of the family: s_j = base+2j, c_j = base+2j+1 */
    /* Chebyshev caches per generator: C[j][n], S[j][n] for 0 <= n <= built */
    MPoly*** cheb_c[2];
    MPoly*** cheb_s[2];
    int*     built[2];
    /* E^q kernels: the call, its argument indices (-1 none), constant factor */
    TmaList  exps;
    long*    exp_hyp;      /* index into args[FAM_HYP] or -1 */
    long*    exp_circ;     /* index into args[FAM_CIRC] or -1 */
    Expr**   exp_const;    /* evaluated E^(constant part), or NULL */
    size_t   exp_cap;
    /* other generators */
    TmaList  gens;
    TmaVarInfo* ginfo;     /* per generator */
    size_t   ginfo_cap;
    int      gen_base;     /* MPoly variable of gens[0] */
    int      nv;           /* total MPoly variables */
    TmaVarInfo* vinfo;     /* per MPoly variable */
    bool     has_kernel;   /* a circular / hyperbolic kernel (not only E^q) */
    bool     has_exp_kernel;
    bool     fail;
    bool     timeout;
} Tma;

/* ------------------------------------------------------------------ */
/*  Walk A: kernel arguments                                          */
/* ------------------------------------------------------------------ */

/* q = A + I B with B the part carried by imaginary numeric coefficients.
 * Owned, evaluated (0 when absent). */
static void tma_split_exponent(const Expr* q, Expr** A, Expr** B) {
    size_t n = tma_head_is(q, SYM_Plus) ? q->data.function.arg_count : 1;
    Expr** ra = malloc((n ? n : 1) * sizeof(Expr*));
    Expr** ia = malloc((n ? n : 1) * sizeof(Expr*));
    size_t na = 0, nb = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* t = tma_head_is(q, SYM_Plus) ? q->data.function.args[i] : q;
        const Expr* c = NULL;
        if (tma_head_is(t, SYM_Complex)) c = t;
        else if (tma_head_is(t, SYM_Times) && t->data.function.arg_count >= 2 &&
                 tma_head_is(t->data.function.args[0], SYM_Complex)) c = t->data.function.args[0];
        if (!c) { ra[na++] = expr_copy((Expr*)t); continue; }
        /* t = (a + b I) rest: a rest to A, b rest to B */
        for (int part = 0; part < 2; part++) {
            Expr* coef = expr_copy(c->data.function.args[part]);
            Expr* term;
            if (c == t) term = coef;
            else {
                size_t m = t->data.function.arg_count;
                Expr** f = malloc(m * sizeof(Expr*));
                f[0] = coef;
                for (size_t k = 1; k < m; k++) f[k] = expr_copy(t->data.function.args[k]);
                term = expr_new_function(expr_new_symbol(SYM_Times), f, m);
                free(f);
            }
            if (part == 0) ra[na++] = term; else ia[nb++] = term;
        }
    }
    *A = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), ra, na));
    *B = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), ia, nb));
    free(ra); free(ia);
}

static bool tma_is_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}

static void tma_walk_kernels(Tma* T, const Expr* e) {
    if (T->fail || e->type != EXPR_FUNCTION) return;
    TmaFam fam;
    if (tma_kernel_head(e, &fam) >= 0) {
        if (T->args[fam].n < TMA_MAX_KERNEL_ARGS || tma_list_find(&T->args[fam], e->data.function.args[0],
                                                                    expr_hash(e->data.function.args[0])) >= 0)
            tma_list_add(&T->args[fam], e->data.function.args[0]);
        else T->fail = true;
        return;                       /* the inside of a kernel is its argument */
    }
    if (tma_is_exp(e)) {
        uint64_t h = expr_hash(e);
        if (tma_list_find(&T->exps, e, h) >= 0) return;
        long k = tma_list_add(&T->exps, e);
        if ((size_t)k >= T->exp_cap) {
            T->exp_cap = T->exp_cap ? 2 * T->exp_cap : 16;
            T->exp_hyp = realloc(T->exp_hyp, T->exp_cap * sizeof(long));
            T->exp_circ = realloc(T->exp_circ, T->exp_cap * sizeof(long));
            T->exp_const = realloc(T->exp_const, T->exp_cap * sizeof(Expr*));
        }
        Expr *A, *B;
        tma_split_exponent(e->data.function.args[1], &A, &B);
        T->exp_hyp[k] = -1; T->exp_circ[k] = -1; T->exp_const[k] = NULL;
        if (!A || !B) T->fail = true;
        if (!T->fail && !tma_is_zero(A)) T->exp_hyp[k] = tma_list_add(&T->args[FAM_HYP], A);
        if (!T->fail && !tma_is_zero(B)) T->exp_circ[k] = tma_list_add(&T->args[FAM_CIRC], B);
        if (A) expr_free(A);
        if (B) expr_free(B);
        return;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        tma_walk_kernels(T, e->data.function.args[i]);
}

/* The variables of the arguments: non-constant symbols, and calls of heads
 * that are not NumericFunction (t[1], f[y]). */
static void tma_walk_vars(const Expr* e, TmaList* V) {
    if (e->type == EXPR_SYMBOL) {
        SymbolDef* d = symtab_lookup(e->data.symbol.name);
        if (!(d && (d->attributes & ATTR_CONSTANT))) tma_list_add(V, e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) { tma_list_add(V, e); return; }
    if (h->data.symbol.name == SYM_Rational || h->data.symbol.name == SYM_Complex) return;
    SymbolDef* d = symtab_lookup(h->data.symbol.name);
    if (!(d && (d->attributes & ATTR_NUMERICFUNCTION))) { tma_list_add(V, e); return; }
    for (size_t i = 0; i < e->data.function.arg_count; i++) tma_walk_vars(e->data.function.args[i], V);
}

static bool tma_free_of(const Expr* e, const TmaList* V) {
    if (tma_list_find(V, e, expr_hash(e)) >= 0) return false;
    if (e->type != EXPR_FUNCTION) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!tma_free_of(e->data.function.args[i], V)) return false;
    return true;
}

static Expr* tma_call1(const char* h, Expr* a) {
    return eval_and_free(expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1));
}

/* The lattice of family fam over the variables V. */
static bool tma_lattice(Tma* T, int fam, const TmaList* V, Expr* vlist) {
    size_t s = T->args[fam].n;
    T->kern[fam] = calloc(s ? s : 1, sizeof(bool));
    T->coord[fam] = calloc(s ? s : 1, sizeof(int64_t*));
    T->ccos[fam] = calloc(s ? s : 1, sizeof(Expr*));
    T->csin[fam] = calloc(s ? s : 1, sizeof(Expr*));
    T->cs_val[fam] = calloc(s ? s : 1, sizeof(TFrac));
    T->sn_val[fam] = calloc(s ? s : 1, sizeof(TFrac));
    Expr** p = malloc((s ? s : 1) * sizeof(Expr*));
    size_t* ix = malloc((s ? s : 1) * sizeof(size_t));
    size_t m = 0;
    for (size_t i = 0; i < s; i++)
        if (!tma_free_of(T->args[fam].e[i], V)) { T->kern[fam][i] = true; ix[m] = i; p[m++] = T->args[fam].e[i]; }
    bool ok = true;
    if (m == 1) {                    /* one argument: its own generator */
        T->r[fam] = 1;
        T->gen[fam] = malloc(sizeof(Expr*));
        T->gen[fam][0] = expr_copy(p[0]);
        T->coord[fam][ix[0]] = malloc(sizeof(int64_t));
        T->coord[fam][ix[0]][0] = 1;
    } else if (m > 1) {
        RtLattice L;
        ok = rt_lattice_build(p, m, vlist, &L);
        if (ok) {
            T->r[fam] = L.r;
            T->gen[fam] = L.gen; L.gen = NULL;
            for (size_t q = 0; q < m && ok; q++) {
                size_t i = ix[q];
                if (!L.coord[q]) { T->kern[fam][i] = false; continue; }   /* undecided: opaque */
                T->coord[fam][i] = L.coord[q]; L.coord[q] = NULL;
                for (size_t j = 0; j < L.r; j++)        /* Sin[n g] by recurrence */
                    if (T->coord[fam][i][j] > TMA_MAX_MULT || T->coord[fam][i][j] < -TMA_MAX_MULT) ok = false;
                if (!tma_is_zero(L.cnst[q])) {
                    const char* hc = fam == FAM_CIRC ? SYM_Cos : SYM_Cosh;
                    const char* hs = fam == FAM_CIRC ? SYM_Sin : SYM_Sinh;
                    T->ccos[fam][i] = tma_call1(hc, expr_copy(L.cnst[q]));
                    T->csin[fam][i] = tma_call1(hs, expr_copy(L.cnst[q]));
                    if (!T->ccos[fam][i] || !T->csin[fam][i]) ok = false;
                }
            }
            rt_lattice_free(&L, m);
        }
    }
    free(p); free(ix);
    if (ok && T->r[fam] > 0) {
        T->cheb_c[fam] = calloc(T->r[fam], sizeof(MPoly**));
        T->cheb_s[fam] = calloc(T->r[fam], sizeof(MPoly**));
        T->built[fam] = malloc(T->r[fam] * sizeof(int));
        for (size_t j = 0; j < T->r[fam]; j++) {
            T->cheb_c[fam][j] = calloc(TMA_MAX_MULT + 1, sizeof(MPoly*));
            T->cheb_s[fam][j] = calloc(TMA_MAX_MULT + 1, sizeof(MPoly*));
            T->built[fam][j] = -1;
        }
    }
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Walk B: generators                                                */
/* ------------------------------------------------------------------ */

static long tma_gen_add(Tma* T, const Expr* e, TmaRed red, int64_t k) {
    size_t before = T->gens.n;
    long g = tma_list_add(&T->gens, e);
    if (T->gens.n > before) {
        if (T->gens.n > T->ginfo_cap) {
            T->ginfo_cap = T->ginfo_cap ? 2 * T->ginfo_cap : 16;
            T->ginfo = realloc(T->ginfo, T->ginfo_cap * sizeof(TmaVarInfo));
        }
        T->ginfo[g].red = red; T->ginfo[g].partner = -1; T->ginfo[g].k = k;
    }
    return g;
}

static Expr* tma_I(void) {
    return expr_new_function(expr_new_symbol(SYM_Complex),
                             (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
}

static bool tma_is_kernel_call(const Tma* T, const Expr* e, TmaFam* fam, long* ai) {
    if (tma_kernel_head(e, fam) < 0) return false;
    const Expr* a = e->data.function.args[0];
    *ai = tma_list_find(&T->args[*fam], a, expr_hash(a));
    return *ai >= 0 && T->kern[*fam][*ai];
}

/* An E^q kernel: at least one part a kernel argument. */
static bool tma_is_exp_kernel(const Tma* T, const Expr* e, long* xi) {
    if (!tma_is_exp(e)) return false;
    *xi = tma_list_find(&T->exps, e, expr_hash(e));
    if (*xi < 0) return false;
    long h = T->exp_hyp[*xi], c = T->exp_circ[*xi];
    return (h >= 0 && T->kern[FAM_HYP][h]) || (c >= 0 && T->kern[FAM_CIRC][c]);
}

static void tma_walk_gens(Tma* T, const Expr* e) {
    if (T->fail) return;
    if (tma_inexact(e)) { T->fail = true; return; }
    if (tma_is_rat(e)) return;
    if (tma_is_complex_rat(e)) {
        Expr* i = tma_I();
        tma_gen_add(T, i, RED_SQUARE, -1);
        expr_free(i);
        return;
    }
    if (e->type != EXPR_FUNCTION) { tma_gen_add(T, e, RED_NONE, 0); return; }
    if (tma_head_is(e, SYM_Plus) || tma_head_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++) tma_walk_gens(T, e->data.function.args[i]);
        return;
    }
    TmaFam fam; long ai;
    if (tma_is_kernel_call(T, e, &fam, &ai)) {
        T->has_kernel = true;
        if (T->ccos[fam][ai]) { tma_walk_gens(T, T->ccos[fam][ai]); tma_walk_gens(T, T->csin[fam][ai]); }
        return;
    }
    long xi;
    if (tma_is_exp_kernel(T, e, &xi)) {
        T->has_exp_kernel = true;
        long h = T->exp_hyp[xi], c = T->exp_circ[xi];
        /* a part free of the variables is a constant factor, E^A or E^(I B) */
        if (!T->exp_const[xi]) {
            Expr* A = NULL; Expr* B = NULL;
            if (h >= 0 && !T->kern[FAM_HYP][h]) A = expr_copy(T->args[FAM_HYP].e[h]);
            if (c >= 0 && !T->kern[FAM_CIRC][c])
                B = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ tma_I(), expr_copy(T->args[FAM_CIRC].e[c]) }, 2));
            Expr* q = A && B ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ A, B }, 2))
                    : A ? A : B;
            if (q) T->exp_const[xi] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                                                      (Expr*[]){ expr_new_symbol(SYM_E), q }, 2));
        }
        if (h >= 0 && T->kern[FAM_HYP][h] && T->ccos[FAM_HYP][h]) {
            tma_walk_gens(T, T->ccos[FAM_HYP][h]); tma_walk_gens(T, T->csin[FAM_HYP][h]);
        }
        if (c >= 0 && T->kern[FAM_CIRC][c]) {
            Expr* i = tma_I(); tma_gen_add(T, i, RED_SQUARE, -1); expr_free(i);
            if (T->ccos[FAM_CIRC][c]) { tma_walk_gens(T, T->ccos[FAM_CIRC][c]); tma_walk_gens(T, T->csin[FAM_CIRC][c]); }
        }
        if (T->exp_const[xi]) {
            /* never itself an E^q kernel: its exponent is free of the variables */
            const Expr* k = T->exp_const[xi];
            if (tma_is_exp(k)) tma_gen_add(T, k, RED_NONE, 0);
            else tma_walk_gens(T, k);
        }
        return;
    }
    if (tma_head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        int64_t k; bool neg;
        if (tma_is_sqrt_int(e, &k, &neg)) {
            Expr* r = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_new_integer(k),
                          expr_new_function(expr_new_symbol(SYM_Rational),
                              (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2) }, 2);
            tma_gen_add(T, r, RED_SQUARE, k);
            expr_free(r);
            return;
        }
        const Expr* x = e->data.function.args[1];
        if (x->type == EXPR_INTEGER && x->data.integer >= -TMA_MAX_POW && x->data.integer <= TMA_MAX_POW) {
            tma_walk_gens(T, e->data.function.args[0]);
            return;
        }
    }
    tma_gen_add(T, e, RED_NONE, 0);
}

/* ------------------------------------------------------------------ */
/*  Polynomial arithmetic in the quotient ring                        */
/* ------------------------------------------------------------------ */

static bool tma_too_big(Tma* T, const MPoly* p) {
    if (p && p->n_terms > TMA_MAX_TERMS) { T->fail = true; return true; }
    return false;
}

/* Reduce p (consumed) by c^2 -> 1 -+ s^2 and v^2 -> k.  One pass suffices:
 * a rewrite introduces only s and constants, neither of them reducible. */
static MPoly* tma_reduce(Tma* T, MPoly* p) {
    int nv = T->nv;
    bool any = false;
    for (size_t i = 0; i < p->n_terms && !any; i++) {
        const int* row = p->exps + i * (size_t)nv;
        for (int v = 0; v < nv; v++)
            if (row[v] >= 2 && T->vinfo[v].red != RED_NONE) { any = true; break; }
    }
    if (!any) return p;
    MPoly* out = mpoly_new(nv);
    mpoly_reserve(out, p->n_terms * 2);
    /* expansion buffer of one term */
    size_t cap = 64, n = 0;
    int* ex = malloc(cap * (size_t)nv * sizeof(int));
    mpz_t* co = malloc(cap * sizeof(mpz_t));
    for (size_t c = 0; c < cap; c++) mpz_init(co[c]);
    mpz_t bin, t;
    mpz_init(bin); mpz_init(t);
    for (size_t i = 0; i < p->n_terms; i++) {
        n = 1;
        memcpy(ex, p->exps + i * (size_t)nv, (size_t)nv * sizeof(int));
        mpz_set(co[0], p->coefs[i]);
        for (int v = 0; v < nv; v++) {
            TmaVarInfo* vi = &T->vinfo[v];
            if (vi->red == RED_NONE) continue;
            /* every term of the buffer shares the exponent of v (only
             * partners, never reducible variables, change below) */
            int e = ex[v];
            if (e < 2) continue;
            int q = e / 2;
            for (size_t m = 0; m < n; m++) ex[m * (size_t)nv + v] = e % 2;
            if (vi->red == RED_SQUARE) {
                mpz_set_si(t, 1);
                for (int k = 0; k < q; k++) mpz_mul_si(t, t, (long)vi->k);
                for (size_t m = 0; m < n; m++) mpz_mul(co[m], co[m], t);
                continue;
            }
            /* (1 + sigma s^2)^q, sigma = -1 circular, +1 hyperbolic */
            int sg = vi->red == RED_CIRC ? -1 : 1;
            size_t nn = n * (size_t)(q + 1);
            if (nn > cap) {
                size_t oc = cap;
                while (cap < nn) cap *= 2;
                ex = realloc(ex, cap * (size_t)nv * sizeof(int));
                co = realloc(co, cap * sizeof(mpz_t));
                for (size_t c = oc; c < cap; c++) mpz_init(co[c]);
            }
            /* fill blocks k = q..1 from the originals at block 0 */
            for (int k = q; k >= 0; k--) {
                mpz_bin_uiui(bin, (unsigned long)q, (unsigned long)k);
                if (sg < 0 && (k & 1)) mpz_neg(bin, bin);
                for (size_t m = 0; m < n; m++) {
                    size_t dst = (size_t)k * n + m;
                    if (k > 0) memcpy(ex + dst * (size_t)nv, ex + m * (size_t)nv, (size_t)nv * sizeof(int));
                    ex[dst * (size_t)nv + vi->partner] += 2 * k;
                    mpz_mul(co[dst], co[m], bin);
                }
            }
            n = nn;
        }
        for (size_t m = 0; m < n; m++) mpoly_push_term(out, ex + m * (size_t)nv, co[m]);
    }
    for (size_t c = 0; c < cap; c++) mpz_clear(co[c]);
    free(co); free(ex);
    mpz_clear(bin); mpz_clear(t);
    mpoly_free(p);
    mpoly_normalize(out);
    return out;
}

static MPoly* tma_mul(Tma* T, const MPoly* a, const MPoly* b) {
    return tma_reduce(T, mpoly_mul(a, b));
}

static bool tma_is_monomial(const MPoly* p) { return p->n_terms == 1; }

static bool tma_poly_is_one(const MPoly* p) {
    if (p->n_terms != 1 || mpz_cmp_ui(p->coefs[0], 1) != 0) return false;
    for (int v = 0; v < p->n_vars; v++) if (p->exps[v]) return false;
    return true;
}

static TFrac tma_frac(MPoly* n, MPoly* d) { TFrac f = { n, d }; return f; }
static void tma_frac_free(TFrac* f) {
    if (f->n) mpoly_free(f->n);
    if (f->d) mpoly_free(f->d);
    f->n = f->d = NULL;
}
static TFrac tma_frac_copy(const TFrac* f) { return tma_frac(mpoly_copy(f->n), mpoly_copy(f->d)); }
static TFrac tma_frac_int(Tma* T, int64_t c) {
    return tma_frac(mpoly_from_int(T->nv, c), mpoly_from_int(T->nv, 1));
}
static TFrac tma_frac_poly(Tma* T, MPoly* n) { return tma_frac(n, mpoly_from_int(T->nv, 1)); }

/* Keep the denominator's leading coefficient positive. */
static void tma_frac_sign(TFrac* f) {
    if (f->d->n_terms > 0 && mpz_sgn(f->d->coefs[0]) < 0) {
        MPoly* n = mpoly_neg(f->n); mpoly_free(f->n); f->n = n;
        MPoly* d = mpoly_neg(f->d); mpoly_free(f->d); f->d = d;
    }
}

/* a * b (both consumed). */
static TFrac tma_frac_mul(Tma* T, TFrac a, TFrac b) {
    TFrac r;
    r.n = tma_mul(T, a.n, b.n);
    r.d = tma_poly_is_one(a.d) ? mpoly_copy(b.d) : tma_poly_is_one(b.d) ? mpoly_copy(a.d) : mpoly_mul(a.d, b.d);
    tma_frac_free(&a); tma_frac_free(&b);
    tma_too_big(T, r.n); tma_too_big(T, r.d);
    return r;
}

/* The monomial lcm(a, b) / a of two monomials. */
static MPoly* tma_mono_cofactor(const MPoly* a, const MPoly* b) {
    int nv = a->n_vars;
    int* ex = malloc((size_t)(nv ? nv : 1) * sizeof(int));
    for (int v = 0; v < nv; v++) {
        int ea = a->exps[v], eb = b->exps[v];
        ex[v] = (eb > ea ? eb : ea) - ea;
    }
    mpz_t l; mpz_init(l);
    mpz_lcm(l, a->coefs[0], b->coefs[0]);
    mpz_divexact(l, l, a->coefs[0]);
    mpz_abs(l, l);
    MPoly* m = mpoly_new(nv);
    mpoly_push_term(m, ex, l);
    mpz_clear(l); free(ex);
    return m;
}

/* a + b (both consumed). */
static TFrac tma_frac_add(Tma* T, TFrac a, TFrac b) {
    TFrac r;
    if (mpoly_eq(a.d, b.d)) {
        r.n = mpoly_add(a.n, b.n);
        r.d = mpoly_copy(a.d);
    } else if (tma_is_monomial(a.d) && tma_is_monomial(b.d)) {
        MPoly* fa = tma_mono_cofactor(a.d, b.d);
        MPoly* fb = tma_mono_cofactor(b.d, a.d);
        MPoly* na = tma_mul(T, a.n, fa);
        MPoly* nb = tma_mul(T, b.n, fb);
        r.n = mpoly_add(na, nb);
        r.d = mpoly_mul(a.d, fa);
        mpoly_free(na); mpoly_free(nb); mpoly_free(fa); mpoly_free(fb);
    } else {
        MPoly* na = tma_mul(T, a.n, b.d);
        MPoly* nb = tma_mul(T, b.n, a.d);
        r.n = mpoly_add(na, nb);
        r.d = mpoly_mul(a.d, b.d);
        mpoly_free(na); mpoly_free(nb);
    }
    tma_frac_free(&a); tma_frac_free(&b);
    tma_too_big(T, r.n); tma_too_big(T, r.d);
    return r;
}

static TFrac tma_frac_neg(TFrac a) {
    MPoly* n = mpoly_neg(a.n); mpoly_free(a.n); a.n = n;
    return a;
}

/* 1/a (consumed); fails on a zero numerator. */
static TFrac tma_frac_inv(Tma* T, TFrac a) {
    if (mpoly_is_zero(a.n)) { T->fail = true; return a; }
    TFrac r = tma_frac(a.d, a.n);
    tma_frac_sign(&r);
    return r;
}

/* a^e (consumed), |e| <= TMA_MAX_POW. */
static TFrac tma_frac_pow(Tma* T, TFrac a, int64_t e) {
    if (e < 0) { a = tma_frac_inv(T, a); if (T->fail) return a; e = -e; }
    TFrac r = tma_frac_int(T, 1);
    while (e > 0 && !T->fail) {
        if (e & 1) r = tma_frac_mul(T, r, tma_frac_copy(&a));
        e >>= 1;
        if (e) { TFrac b = tma_frac_copy(&a); a = tma_frac_mul(T, a, b); }
        if (tc_deadline_passed()) { T->timeout = T->fail = true; }
    }
    tma_frac_free(&a);
    return r;
}

/* ------------------------------------------------------------------ */
/*  Kernel values                                                     */
/* ------------------------------------------------------------------ */

static MPoly* tma_var(Tma* T, int v) { return mpoly_monomial(T->nv, v, 1, 1); }

/* Cos-ish and Sin-ish of n g_j, n >= 0, by the recurrences
 *   C_{n+1} = C_n c - sigma S_n s,  S_{n+1} = S_n c + C_n s
 * (sigma = 1 circular, -1 hyperbolic).  Borrowed from the cache. */
static void tma_cheb(Tma* T, int fam, size_t j, int n, MPoly** C, MPoly** S) {
    MPoly** cc = T->cheb_c[fam][j];
    MPoly** ss = T->cheb_s[fam][j];
    int* b = &T->built[fam][j];
    int sv = T->base[fam] + 2 * (int)j, cv = sv + 1;
    if (*b < 0) {
        cc[0] = mpoly_from_int(T->nv, 1);
        ss[0] = mpoly_zero(T->nv);
        *b = 0;
    }
    if (n > 0 && *b < 1) { cc[1] = tma_var(T, cv); ss[1] = tma_var(T, sv); *b = 1; }
    MPoly* s = tma_var(T, sv);
    MPoly* c = tma_var(T, cv);
    while (*b < n && !T->fail) {
        int k = *b;
        MPoly* a1 = tma_mul(T, cc[k], c);
        MPoly* a2 = tma_mul(T, ss[k], s);
        MPoly* b1 = tma_mul(T, ss[k], c);
        MPoly* b2 = tma_mul(T, cc[k], s);
        cc[k + 1] = fam == FAM_CIRC ? mpoly_sub(a1, a2) : mpoly_add(a1, a2);
        ss[k + 1] = mpoly_add(b1, b2);
        mpoly_free(a1); mpoly_free(a2); mpoly_free(b1); mpoly_free(b2);
        *b = k + 1;
        tma_too_big(T, cc[k + 1]);
    }
    mpoly_free(s); mpoly_free(c);
    *C = cc[n]; *S = ss[n];
}

static TFrac tma_convert(Tma* T, const Expr* e);

/* Cos-ish / Sin-ish of kernel argument i of family fam (owned copies). */
static void tma_arg_value(Tma* T, int fam, long i, TFrac* C, TFrac* S) {
    if (!T->cs_val[fam][i].n) {
        TFrac c = tma_frac_int(T, 1), s = tma_frac_int(T, 0);
        int64_t* row = T->coord[fam][i];
        for (size_t j = 0; j < T->r[fam] && !T->fail; j++) {
            int64_t n = row[j];
            if (n == 0) continue;
            MPoly *Cn, *Sn;
            tma_cheb(T, fam, j, (int)(n < 0 ? -n : n), &Cn, &Sn);
            if (T->fail) break;
            TFrac cj = tma_frac_poly(T, mpoly_copy(Cn));
            TFrac sj = tma_frac_poly(T, n < 0 ? mpoly_neg(Sn) : mpoly_copy(Sn));
            /* (c, s) * (cj, sj): angle addition */
            TFrac cc = tma_frac_mul(T, tma_frac_copy(&c), tma_frac_copy(&cj));
            TFrac ss = tma_frac_mul(T, tma_frac_copy(&s), tma_frac_copy(&sj));
            TFrac sc = tma_frac_mul(T, s, cj);       /* last uses: consumed */
            TFrac cs = tma_frac_mul(T, c, sj);
            c = tma_frac_add(T, cc, fam == FAM_CIRC ? tma_frac_neg(ss) : ss);
            s = tma_frac_add(T, sc, cs);
        }
        if (!T->fail && T->ccos[fam][i]) {
            TFrac k = tma_convert(T, T->ccos[fam][i]);
            TFrac q = T->fail ? tma_frac_int(T, 0) : tma_convert(T, T->csin[fam][i]);
            TFrac ck = tma_frac_mul(T, tma_frac_copy(&c), tma_frac_copy(&k));
            TFrac sq = tma_frac_mul(T, tma_frac_copy(&s), tma_frac_copy(&q));
            TFrac sk = tma_frac_mul(T, s, k);         /* last uses: consumed */
            TFrac cq = tma_frac_mul(T, c, q);
            c = tma_frac_add(T, ck, fam == FAM_CIRC ? tma_frac_neg(sq) : sq);
            s = tma_frac_add(T, sk, cq);
        }
        T->cs_val[fam][i] = c;
        T->sn_val[fam][i] = s;
    }
    *C = tma_frac_copy(&T->cs_val[fam][i]);
    *S = tma_frac_copy(&T->sn_val[fam][i]);
}

static TFrac tma_number(Tma* T, const Expr* e) {
    mpz_t a, b;                         /* expr_to_mpz initialises */
    if (tma_is_int(e)) { expr_to_mpz(e, a); mpz_init_set_ui(b, 1); }
    else { expr_to_mpz(e->data.function.args[0], a); expr_to_mpz(e->data.function.args[1], b); }
    TFrac f = tma_frac(mpoly_from_mpz(T->nv, a), mpoly_from_mpz(T->nv, b));
    mpz_clear(a); mpz_clear(b);
    tma_frac_sign(&f);
    return f;
}

static TFrac tma_gen_value(Tma* T, const Expr* e) {
    long g = tma_list_find(&T->gens, e, expr_hash(e));
    if (g < 0) { T->fail = true; return tma_frac_int(T, 0); }
    return tma_frac_poly(T, tma_var(T, T->gen_base + (int)g));
}

static TFrac tma_convert(Tma* T, const Expr* e) {
    if (T->fail) return tma_frac_int(T, 0);
    if (tma_is_rat(e)) return tma_number(T, e);
    if (tma_is_complex_rat(e)) {
        Expr* i = tma_I();
        TFrac iv = tma_gen_value(T, i);
        expr_free(i);
        TFrac re = tma_number(T, e->data.function.args[0]);
        TFrac im = tma_number(T, e->data.function.args[1]);
        return tma_frac_add(T, re, tma_frac_mul(T, im, iv));
    }
    if (e->type != EXPR_FUNCTION) return tma_gen_value(T, e);
    if (tma_head_is(e, SYM_Plus)) {
        /* bucket the addends by denominator: one normalisation per bucket */
        size_t n = e->data.function.arg_count;
        TFrac* bk = malloc(n * sizeof(TFrac));
        size_t nb = 0;
        for (size_t i = 0; i < n && !T->fail; i++) {
            TFrac t = tma_convert(T, e->data.function.args[i]);
            if (T->fail) { tma_frac_free(&t); break; }
            size_t k = 0;
            while (k < nb && !mpoly_eq(bk[k].d, t.d)) k++;
            if (k == nb) { bk[nb++] = t; continue; }
            /* append t's terms; normalised once at the end */
            for (size_t m = 0; m < t.n->n_terms; m++)
                mpoly_push_term(bk[k].n, t.n->exps + m * (size_t)T->nv, t.n->coefs[m]);
            tma_frac_free(&t);
            if (tc_deadline_passed()) T->timeout = T->fail = true;
        }
        TFrac r = tma_frac_int(T, 0);
        for (size_t k = 0; k < nb; k++) {
            mpoly_normalize(bk[k].n);
            if (T->fail) tma_frac_free(&bk[k]);
            else r = tma_frac_add(T, r, bk[k]);
        }
        free(bk);
        return r;
    }
    if (tma_head_is(e, SYM_Times)) {
        TFrac r = tma_frac_int(T, 1);
        for (size_t i = 0; i < e->data.function.arg_count && !T->fail; i++) {
            r = tma_frac_mul(T, r, tma_convert(T, e->data.function.args[i]));
            if (tc_deadline_passed()) T->timeout = T->fail = true;
        }
        return r;
    }
    TmaFam fam; long ai;
    int kh = tma_kernel_head(e, &fam);
    if (kh >= 0 && tma_is_kernel_call(T, e, &fam, &ai)) {
        TFrac C, S;
        tma_arg_value(T, fam, ai, &C, &S);
        switch (kh) {
        case 0: tma_frac_free(&C); return S;
        case 1: tma_frac_free(&S); return C;
        case 2: return tma_frac_mul(T, S, tma_frac_inv(T, C));
        case 3: return tma_frac_mul(T, C, tma_frac_inv(T, S));
        case 4: tma_frac_free(&S); return tma_frac_inv(T, C);
        default: tma_frac_free(&C); return tma_frac_inv(T, S);
        }
    }
    long xi;
    if (tma_is_exp_kernel(T, e, &xi)) {
        TFrac r = tma_frac_int(T, 1);
        long h = T->exp_hyp[xi], c = T->exp_circ[xi];
        if (h >= 0 && T->kern[FAM_HYP][h]) {           /* Cosh + Sinh */
            TFrac C, S;
            tma_arg_value(T, FAM_HYP, h, &C, &S);
            r = tma_frac_mul(T, r, tma_frac_add(T, C, S));
        }
        if (c >= 0 && T->kern[FAM_CIRC][c]) {          /* Cos + I Sin */
            TFrac C, S;
            tma_arg_value(T, FAM_CIRC, c, &C, &S);
            Expr* i = tma_I();
            TFrac iv = tma_gen_value(T, i);
            expr_free(i);
            r = tma_frac_mul(T, r, tma_frac_add(T, C, tma_frac_mul(T, iv, S)));
        }
        if (T->exp_const[xi]) {
            const Expr* k = T->exp_const[xi];
            r = tma_frac_mul(T, r, tma_is_exp(k) ? tma_gen_value(T, k) : tma_convert(T, k));
        }
        return r;
    }
    if (tma_head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        int64_t k; bool neg;
        if (tma_is_sqrt_int(e, &k, &neg)) {
            Expr* r = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_new_integer(k),
                          expr_new_function(expr_new_symbol(SYM_Rational),
                              (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2) }, 2);
            TFrac v = tma_gen_value(T, r);
            expr_free(r);
            if (neg) v = tma_frac_mul(T, v, tma_frac(mpoly_from_int(T->nv, 1), mpoly_from_int(T->nv, k)));
            return v;
        }
        const Expr* x = e->data.function.args[1];
        if (x->type == EXPR_INTEGER && x->data.integer >= -TMA_MAX_POW && x->data.integer <= TMA_MAX_POW)
            return tma_frac_pow(T, tma_convert(T, e->data.function.args[0]), x->data.integer);
    }
    return tma_gen_value(T, e);
}

/* ------------------------------------------------------------------ */
/*  Rendering                                                         */
/* ------------------------------------------------------------------ */

/* Divide n and d by the gcd of all their coefficients. */
static void tma_content(TFrac* f) {
    mpz_t g; mpz_init(g);
    for (size_t i = 0; i < f->n->n_terms; i++) mpz_gcd(g, g, f->n->coefs[i]);
    for (size_t i = 0; i < f->d->n_terms; i++) mpz_gcd(g, g, f->d->coefs[i]);
    if (mpz_cmp_ui(g, 1) > 0) {
        for (size_t i = 0; i < f->n->n_terms; i++) mpz_divexact(f->n->coefs[i], f->n->coefs[i], g);
        for (size_t i = 0; i < f->d->n_terms; i++) mpz_divexact(f->d->coefs[i], f->d->coefs[i], g);
    }
    mpz_clear(g);
}

static Expr* tma_render(Tma* T, TFrac* f) {
    Expr** vars = malloc((size_t)T->nv * sizeof(Expr*));
    for (int fam = 0; fam < 2; fam++)
        for (size_t j = 0; j < T->r[fam]; j++) {
            vars[T->base[fam] + 2 * (int)j] = tma_call1(fam == FAM_CIRC ? SYM_Sin : SYM_Sinh, expr_copy(T->gen[fam][j]));
            vars[T->base[fam] + 2 * (int)j + 1] = tma_call1(fam == FAM_CIRC ? SYM_Cos : SYM_Cosh, expr_copy(T->gen[fam][j]));
        }
    for (size_t g = 0; g < T->gens.n; g++) vars[T->gen_base + (int)g] = expr_copy(T->gens.e[g]);
    tma_content(f);
    Expr* n = mpoly_to_expr(f->n, vars);
    Expr* d = mpoly_to_expr(f->d, vars);
    for (int v = 0; v < T->nv; v++) expr_free(vars[v]);
    free(vars);
    Expr* q = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ n,
                  expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ d, expr_new_integer(-1) }, 2) }, 2);
    return eval_and_free(q);
}

/* ------------------------------------------------------------------ */
/*  Entry point                                                       */
/* ------------------------------------------------------------------ */

static bool tma_has_trig_head(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    TmaFam fam;
    if (tma_kernel_head(e, &fam) >= 0) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (tma_has_trig_head(e->data.function.args[i])) return true;
    return false;
}

static void tma_free(Tma* T) {
    for (int fam = 0; fam < 2; fam++) {
        size_t s = T->args[fam].n;
        for (size_t i = 0; i < s; i++) {
            if (T->coord[fam]) free(T->coord[fam][i]);
            if (T->ccos[fam] && T->ccos[fam][i]) expr_free(T->ccos[fam][i]);
            if (T->csin[fam] && T->csin[fam][i]) expr_free(T->csin[fam][i]);
            if (T->cs_val[fam]) tma_frac_free(&T->cs_val[fam][i]);
            if (T->sn_val[fam]) tma_frac_free(&T->sn_val[fam][i]);
        }
        free(T->kern[fam]); free(T->coord[fam]); free(T->ccos[fam]); free(T->csin[fam]);
        free(T->cs_val[fam]); free(T->sn_val[fam]);
        for (size_t j = 0; j < T->r[fam]; j++) {
            if (T->gen[fam] && T->gen[fam][j]) expr_free(T->gen[fam][j]);
            if (T->cheb_c[fam]) {
                for (int n = 0; n <= T->built[fam][j]; n++) {
                    if (T->cheb_c[fam][j][n]) mpoly_free(T->cheb_c[fam][j][n]);
                    if (T->cheb_s[fam][j][n]) mpoly_free(T->cheb_s[fam][j][n]);
                }
                free(T->cheb_c[fam][j]); free(T->cheb_s[fam][j]);
            }
        }
        free(T->gen[fam]); free(T->cheb_c[fam]); free(T->cheb_s[fam]); free(T->built[fam]);
        tma_list_free(&T->args[fam]);
    }
    for (size_t i = 0; i < T->exps.n; i++) if (T->exp_const[i]) expr_free(T->exp_const[i]);
    free(T->exp_hyp); free(T->exp_circ); free(T->exp_const);
    tma_list_free(&T->exps);
    tma_list_free(&T->gens);
    free(T->ginfo); free(T->vinfo);
}

Expr* simp_trig_multiangle(const Expr* input, bool want_form) {
    if (!input || input->type != EXPR_FUNCTION || !tma_has_trig_head(input)) return NULL;
    if (tma_inexact(input)) return NULL;
    Tma T;
    memset(&T, 0, sizeof T);
    Expr* result = NULL;

    /* 1-2. kernels, variables, lattices */
    tma_walk_kernels(&T, input);
    TmaList V = { NULL, NULL, 0, 0 };
    if (!T.fail)
        for (int fam = 0; fam < 2; fam++)
            for (size_t i = 0; i < T.args[fam].n; i++) tma_walk_vars(T.args[fam].e[i], &V);
    if (T.fail || V.n == 0 || V.n > TMA_MAX_VARS) goto done;
    {
        Expr** vv = malloc(V.n * sizeof(Expr*));
        for (size_t i = 0; i < V.n; i++) vv[i] = expr_copy(V.e[i]);
        Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), vv, V.n);
        free(vv);
        bool ok = tma_lattice(&T, FAM_CIRC, &V, vlist) && tma_lattice(&T, FAM_HYP, &V, vlist);
        expr_free(vlist);
        if (!ok) goto done;
    }
    /* 3. generators and the variable layout */
    tma_walk_gens(&T, input);
    if (T.fail || !T.has_kernel) goto done;
    T.base[FAM_CIRC] = 0;
    T.base[FAM_HYP] = 2 * (int)T.r[FAM_CIRC];
    T.gen_base = T.base[FAM_HYP] + 2 * (int)T.r[FAM_HYP];
    T.nv = T.gen_base + (int)T.gens.n;
    T.vinfo = calloc((size_t)T.nv, sizeof(TmaVarInfo));
    for (int fam = 0; fam < 2; fam++)
        for (size_t j = 0; j < T.r[fam]; j++) {
            int cv = T.base[fam] + 2 * (int)j + 1;
            T.vinfo[cv].red = fam == FAM_CIRC ? RED_CIRC : RED_HYP;
            T.vinfo[cv].partner = cv - 1;
        }
    for (size_t g = 0; g < T.gens.n; g++) T.vinfo[T.gen_base + (int)g] = T.ginfo[g];

    /* the kernel arithmetic: evaluator-free, abort-protected, polled */
    abort_protect_push();
    TFrac F = tma_convert(&T, input);
    bool zero = false, render = false;
    if (!T.fail) {
        if (mpoly_is_zero(F.n)) {
            MPoly* dr = tma_reduce(&T, mpoly_copy(F.d));   /* a 0/0 is no zero */
            zero = !mpoly_is_zero(dr);
            mpoly_free(dr);
        } else render = want_form && !T.has_exp_kernel;
    }
    abort_protect_pop();
    if (T.timeout) tc_note_deadline();
    if (zero) result = expr_new_integer(0);
    else if (render && !T.fail) {
        size_t in = simp_default_complexity(input);
        /* the rendering has at least a leaf per term */
        if (F.n->n_terms + F.d->n_terms < in) {
            Expr* r = tma_render(&T, &F);
            if (r) {
                Expr* c = trigrat_contract(r);
                if (c && simp_default_complexity(c) < simp_default_complexity(r)) { expr_free(r); r = c; }
                else if (c) expr_free(c);
                if (simp_default_complexity(r) < in) result = r;
                else expr_free(r);
            }
        }
    }
    tma_frac_free(&F);
done:
    tma_list_free(&V);
    tma_free(&T);
    return result;
}
