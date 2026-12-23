/* Mathilda -- the finite element method on an interval.  See fem1d.h. */
#include "fem1d.h"
#include "fem_time.h"
#include "ndsolve_common.h"
#include "ndsolve_mol_internal.h"
#include "../compile/compile.h"
#include "../sparse/sparse_la.h"
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../eval.h"
#include "../common.h"
#include "../numeric.h"
#include "../interp.h"
#include "../message.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---- fields: an expression in (t, x), compiled when possible ---- */
typedef struct { Expr* e; CompiledProgram* p; bool is_const; double c; const char* tv; const char* xv; } FeField;

static void fe_field_init(FeField* F, Expr* e, const char* tv, const char* xv) {
    memset(F, 0, sizeof *F);
    F->tv = tv ? tv : intern_symbol("NDSolve`FEM`t1d"); F->xv = xv;
    F->e = e ? eval_and_free(expr_copy(e)) : expr_new_integer(0);
    double v;
    if (nd_eval_to_double(F->e, numeric_machine_spec(), &v) && isfinite(v)) { F->is_const = true; F->c = v; return; }
    const char* nm[2] = { F->tv, xv };
    CompileType ty[2] = { CT_REAL, CT_REAL };
    F->p = compile_expr(F->e, nm, ty, 2);
    if (F->p && compiled_result_type(F->p) != CT_REAL) { compiled_free(F->p); F->p = NULL; }
}
static void fe_field_free(FeField* F) { expr_free(F->e); compiled_free(F->p); memset(F, 0, sizeof *F); }

static bool fe_field_eval(FeField* F, double t, const double* x, size_t n, double* out) {
    if (F->is_const) { for (size_t i = 0; i < n; i++) out[i] = F->c; return true; }
    if (F->p) {
        bool ok = true;
        for (size_t i = 0; i < n && ok; i++) { double a[2] = { t, x[i] }; ok = compiled_eval_real(F->p, a, &out[i]) && isfinite(out[i]); }
        if (ok) return true;
    }
    Expr* lt = expr_new_symbol(F->tv); Expr* lx = expr_new_symbol(F->xv);
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        Expr* lits[2] = { lt, lx }; Expr* subs[2] = { expr_new_real(t), expr_new_real(x[i]) };
        Expr* r = nd_replace_all(expr_copy(F->e), lits, subs, 2);
        expr_free(subs[0]); expr_free(subs[1]);
        ok = r && nd_eval_to_double(r, numeric_machine_spec(), &out[i]) && isfinite(out[i]);
        expr_free(r);
    }
    expr_free(lt); expr_free(lx);
    return ok;
}

static bool fe_contains(const Expr* e, const char* nm) {
    if (!e || !nm) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == nm;
    if (e->type == EXPR_FUNCTION) {
        if (fe_contains(e->data.function.head, nm)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) if (fe_contains(e->data.function.args[i], nm)) return true;
    }
    return false;
}

static Expr* fe_D(Expr* f, Expr* s) {
    Expr* a[2] = { expr_copy(f), expr_copy(s) };
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_D), a, 2));
}

static const char* fe_key(const Expr* r) {
    if (!r || r->type != EXPR_FUNCTION || r->data.function.arg_count != 2) return NULL;
    if (!head_is((Expr*)r, SYM_Rule) && !head_is((Expr*)r, SYM_RuleDelayed)) return NULL;
    const Expr* l = r->data.function.args[0];
    return l->type == EXPR_SYMBOL ? l->data.symbol.name : l->type == EXPR_STRING ? l->data.string : NULL;
}

static const Expr* fe_find(const Expr* e, const char* name) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    const char* k = fe_key(e);
    if (k && strcmp(k, name) == 0) return e->data.function.args[1];
    for (size_t i = 0; i < e->data.function.arg_count; i++) { const Expr* r = fe_find(e->data.function.args[i], name); if (r) return r; }
    return NULL;
}

static bool fe_has_string(const Expr* e, const char* s) {
    if (!e) return false;
    if (e->type == EXPR_STRING) return strcmp(e->data.string, s) == 0;
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++) if (fe_has_string(e->data.function.args[i], s)) return true;
    return false;
}

bool fem1d_requested(Expr** opts, size_t nopt) {
    for (size_t i = 0; i < nopt; i++) {
        const char* k = fe_key(opts[i]);
        if (k && k == SYM_Method && fe_has_string(opts[i]->data.function.args[1], "FiniteElement")) return true;
    }
    return false;
}

bool fem1d_region(const Expr* spec, const char** xvar, double* a, double* b) {
    if (!head_is((Expr*)spec, SYM_Element) || spec->data.function.arg_count != 2) return false;
    const Expr* vs = spec->data.function.args[0];
    if (!head_is((Expr*)vs, SYM_List) || vs->data.function.arg_count != 1 || vs->data.function.args[0]->type != EXPR_SYMBOL) return false;
    Expr* reg = eval_and_free(expr_copy(spec->data.function.args[1]));
    bool ok = false;
    double p, q;
    if (head_is(reg, intern_symbol("Line")) && reg->data.function.arg_count == 1 && head_is(reg->data.function.args[0], SYM_List)
        && reg->data.function.args[0]->data.function.arg_count == 2) {
        Expr* L = reg->data.function.args[0];
        Expr* e0 = L->data.function.args[0]; Expr* e1 = L->data.function.args[1];
        if (head_is(e0, SYM_List) && e0->data.function.arg_count == 1) e0 = e0->data.function.args[0];
        if (head_is(e1, SYM_List) && e1->data.function.arg_count == 1) e1 = e1->data.function.args[0];
        ok = nd_to_double(e0, &p) && nd_to_double(e1, &q);
    } else if (head_is(reg, intern_symbol("Interval")) && reg->data.function.arg_count == 1
               && head_is(reg->data.function.args[0], SYM_List) && reg->data.function.args[0]->data.function.arg_count == 2) {
        ok = nd_to_double(reg->data.function.args[0]->data.function.args[0], &p)
          && nd_to_double(reg->data.function.args[0]->data.function.args[1], &q);
    }
    expr_free(reg);
    if (!ok || !(q != p)) return false;
    *xvar = vs->data.function.args[0]->data.symbol.name;
    *a = p < q ? p : q; *b = p < q ? q : p;
    return true;
}

/* ---- the problem ---- */
#define FE_MAXNV 8
typedef struct {
    const char* u; bool applied; int nv;       /* nv = 1 (u[x]) or 2 (u[t, x]) */
    const char *tv, *xv;
    double a, b;
    double m1, m2;
    FeField a2, a2p, a1, a0, r0;
    int nnv; double nvs[FE_MAXNV]; FeField nvg0[FE_MAXNV], nvg1[FE_MAXNV]; Expr* nvpred[FE_MAXNV];
    int nvside[FE_MAXNV];                      /* bitmask: 1 left, 2 right */
    /* end conditions: kind 0 none (natural), 1 Dirichlet g, 2 Robin alpha u + beta u' + rho == 0 */
    int kind[2]; FeField g[2], gd[2], gdd[2]; double alpha[2], beta[2]; FeField rho[2];
    Expr* ic[2];
    /* mesh */
    int order; int64_t ne, nn; double* x;
    int64_t* map; int64_t nfree, nfix; int64_t fixnode[2];
} FeProb;

/* literal f[...] / Derivative[..][f][...] match: orders (ot, ox), args */
static bool fe_app(const FeProb* P, const Expr* e, int* ot, int* ox, const Expr** args) {
    if (!e || e->type != EXPR_FUNCTION || (int)e->data.function.arg_count != P->nv) return false;
    const Expr* h = e->data.function.head;
    int o[2] = { 0, 0 };
    if (h->type == EXPR_SYMBOL) { if (h->data.symbol.name != P->u) return false; }
    else if (h->type == EXPR_FUNCTION && h->data.function.arg_count == 1 && h->data.function.args[0]->type == EXPR_SYMBOL
             && h->data.function.args[0]->data.symbol.name == P->u && head_is(h->data.function.head, SYM_Derivative)
             && (int)h->data.function.head->data.function.arg_count == P->nv) {
        for (int i = 0; i < P->nv; i++) {
            const Expr* d = h->data.function.head->data.function.args[i];
            if (d->type != EXPR_INTEGER) return false;
            o[i] = (int)d->data.integer;
        }
    } else return false;
    if (P->nv == 2) { *ot = o[0]; *ox = o[1]; } else { *ot = 0; *ox = o[0]; }
    for (int i = 0; i < P->nv; i++) args[i] = e->data.function.args[i];
    return true;
}

typedef struct { const Expr* node; int ot, ox; const Expr* args[2]; } FeAppRec;
static void fe_collect(const FeProb* P, const Expr* e, FeAppRec* out, int* n, int max) {
    if (!e) return;
    FeAppRec r;
    if (fe_app(P, e, &r.ot, &r.ox, r.args)) { r.node = e; if (*n < max) out[(*n)++] = r; }
    if (e->type == EXPR_FUNCTION) {
        fe_collect(P, e->data.function.head, out, n, max);
        for (size_t i = 0; i < e->data.function.arg_count; i++) fe_collect(P, e->data.function.args[i], out, n, max);
    }
}

static void fe_collect_nv(const Expr* e, const char* NV, Expr** out, int* n) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (head_is((Expr*)e, NV)) {
        for (int k = 0; k < *n; k++) if (expr_eq(out[k], e)) return;
        if (*n < FE_MAXNV) out[(*n)++] = (Expr*)e;
        return;
    }
    fe_collect_nv(e->data.function.head, NV, out, n);
    for (size_t i = 0; i < e->data.function.arg_count; i++) fe_collect_nv(e->data.function.args[i], NV, out, n);
}

/* the residual with every application replaced by U, Ux, Uxx, Ut, Utt */
static Expr* fe_symbolize(const FeProb* P, Expr* R, Expr* const* syms, bool* ok) {
    FeAppRec ap[64]; int na = 0;
    fe_collect(P, R, ap, &na, 64);
    Expr* lits[64]; Expr* subs[64]; int nl = 0;
    for (int i = 0; i < na; i++) {
        bool interior = true;
        if (P->nv == 2 && !(ap[i].args[0]->type == EXPR_SYMBOL && ap[i].args[0]->data.symbol.name == P->tv)) interior = false;
        const Expr* xa = ap[i].args[P->nv - 1];
        if (!(xa->type == EXPR_SYMBOL && xa->data.symbol.name == P->xv)) interior = false;
        int idx = -1;
        if (ap[i].ot == 0 && ap[i].ox <= 2) idx = ap[i].ox;            /* U, Ux, Uxx */
        else if (ap[i].ox == 0 && ap[i].ot <= 2) idx = 2 + ap[i].ot;   /* Ut, Utt    */
        if (!interior || idx < 0) { *ok = false; break; }
        lits[nl] = expr_copy((Expr*)ap[i].node); subs[nl] = expr_copy(syms[idx]); nl++;
    }
    Expr* r = *ok ? nd_replace_all(expr_copy(R), lits, subs, (size_t)nl) : NULL;
    for (int i = 0; i < nl; i++) { expr_free(lits[i]); expr_free(subs[i]); }
    return r;
}

static void fe_prob_free(FeProb* P) {
    fe_field_free(&P->a2); fe_field_free(&P->a2p); fe_field_free(&P->a1); fe_field_free(&P->a0); fe_field_free(&P->r0);
    for (int k = 0; k < P->nnv; k++) { fe_field_free(&P->nvg0[k]); fe_field_free(&P->nvg1[k]); expr_free(P->nvpred[k]); }
    for (int e = 0; e < 2; e++) { fe_field_free(&P->g[e]); fe_field_free(&P->gd[e]); fe_field_free(&P->gdd[e]); fe_field_free(&P->rho[e]); }
    expr_free(P->ic[0]); expr_free(P->ic[1]);
    free(P->x); free(P->map);
}

/* ---- sparse assembly ---- */
typedef struct { int64_t n, m, cnt, cap; int64_t* r; int64_t* c; double* v; } FeCoo;
static void fe_coo_add(FeCoo* A, int64_t i, int64_t j, double v) {
    if (v == 0.0) return;
    if (A->cnt == A->cap) {
        A->cap = A->cap ? 2 * A->cap : 1024;
        A->r = realloc(A->r, sizeof(int64_t) * (size_t)A->cap); A->c = realloc(A->c, sizeof(int64_t) * (size_t)A->cap);
        A->v = realloc(A->v, sizeof(double) * (size_t)A->cap);
    }
    A->r[A->cnt] = i; A->c[A->cnt] = j; A->v[A->cnt] = v; A->cnt++;
}
typedef struct { int64_t n; int64_t* rp; int64_t* ci; double* x; } FeCsr;
static void fe_csr(const FeCoo* A, FeCsr* C, bool diag) {
    int64_t n = A->n;
    int64_t extra = diag ? n : 0;
    int64_t* cnt = calloc((size_t)n + 1, sizeof(int64_t));
    for (int64_t k = 0; k < A->cnt; k++) cnt[A->r[k] + 1]++;
    if (diag) for (int64_t i = 0; i < n; i++) cnt[i + 1]++;
    for (int64_t i = 0; i < n; i++) cnt[i + 1] += cnt[i];
    int64_t tot = A->cnt + extra;
    int64_t* ci = malloc(sizeof(int64_t) * (size_t)(tot ? tot : 1)); double* x = malloc(sizeof(double) * (size_t)(tot ? tot : 1));
    int64_t* pos = malloc(sizeof(int64_t) * (size_t)(n + 1)); memcpy(pos, cnt, sizeof(int64_t) * (size_t)(n + 1));
    for (int64_t k = 0; k < A->cnt; k++) { int64_t p = pos[A->r[k]]++; ci[p] = A->c[k]; x[p] = A->v[k]; }
    if (diag) for (int64_t i = 0; i < n; i++) { int64_t p = pos[i]++; ci[p] = i; x[p] = 0.0; }
    C->rp = malloc(sizeof(int64_t) * (size_t)(n + 1)); C->rp[0] = 0; C->n = n;
    int64_t w = 0;
    for (int64_t i = 0; i < n; i++) {
        int64_t s = cnt[i], e = cnt[i + 1];
        for (int64_t a = s + 1; a < e; a++) {
            int64_t c = ci[a]; double v = x[a]; int64_t b = a - 1;
            while (b >= s && ci[b] > c) { ci[b + 1] = ci[b]; x[b + 1] = x[b]; b--; }
            ci[b + 1] = c; x[b + 1] = v;
        }
        for (int64_t a = s; a < e; a++) {
            if (w > C->rp[i] && ci[w - 1] == ci[a]) x[w - 1] += x[a];
            else { ci[w] = ci[a]; x[w] = x[a]; w++; }
        }
        C->rp[i + 1] = w;
    }
    C->ci = ci; C->x = x;
    free(cnt); free(pos);
}
static void fe_csr_free(FeCsr* C) { free(C->rp); free(C->ci); free(C->x); memset(C, 0, sizeof *C); }

static const double GLX[5] = { 0.0469100770306680, 0.2307653449471585, 0.5, 0.7692346550528415, 0.9530899229693320 };
static const double GLW[5] = { 0.1184634425280945, 0.2393143352496832, 0.2844444444444444, 0.2393143352496832, 0.1184634425280945 };

static void fe_shape(int order, double s, double* N, double* dN) {
    if (order == 1) { N[0] = 1 - s; N[1] = s; dN[0] = -1; dN[1] = 1; return; }
    N[0] = (1 - s) * (1 - 2 * s); N[1] = 4 * s * (1 - s); N[2] = s * (2 * s - 1);
    dN[0] = 4 * s - 3; dN[1] = 4 - 8 * s; dN[2] = 4 * s - 1;
}

/* assemble K', M (free x free), Kc, Mc (free x fixed) */
static bool fe_assemble(FeProb* P, FeCsr* K, FeCsr* M, FeCsr* Kc, FeCsr* Mc) {
    int p = P->order, nl = p + 1;
    FeCoo cK = { P->nfree, P->nfree, 0, 0, NULL, NULL, NULL }, cM = cK;
    FeCoo cKc = { P->nfree, P->nfix, 0, 0, NULL, NULL, NULL }, cMc = cKc;
    int64_t nq = P->ne * 5;
    double* qx = malloc(sizeof(double) * (size_t)nq);
    for (int64_t e = 0; e < P->ne; e++) {
        double x0 = P->x[p * e], x1 = P->x[p * e + p];
        for (int q = 0; q < 5; q++) qx[e * 5 + q] = x0 + GLX[q] * (x1 - x0);
    }
    double *va2 = malloc(sizeof(double) * (size_t)nq), *va2p = malloc(sizeof(double) * (size_t)nq);
    double *va1 = malloc(sizeof(double) * (size_t)nq), *va0 = malloc(sizeof(double) * (size_t)nq);
    bool ok = fe_field_eval(&P->a2, 0, qx, (size_t)nq, va2) && fe_field_eval(&P->a2p, 0, qx, (size_t)nq, va2p)
           && fe_field_eval(&P->a1, 0, qx, (size_t)nq, va1) && fe_field_eval(&P->a0, 0, qx, (size_t)nq, va0);
    for (int64_t e = 0; e < P->ne && ok; e++) {
        double x0 = P->x[p * e], x1 = P->x[p * e + p], L = x1 - x0;
        double Ke[3][3] = { { 0 } }, Me[3][3] = { { 0 } };
        for (int q = 0; q < 5; q++) {
            double N[3], dN[3]; fe_shape(p, GLX[q], N, dN);
            double w = GLW[q] * L; int64_t qi = e * 5 + q;
            for (int i = 0; i < nl; i++)
                for (int j = 0; j < nl; j++) {
                    double gj = dN[j] / L, gi = dN[i] / L;
                    Ke[i][j] += w * (-va2[qi] * gj * gi + (va1[qi] - va2p[qi]) * gj * N[i] + va0[qi] * N[j] * N[i]);
                    Me[i][j] += w * N[j] * N[i];
                }
        }
        for (int i = 0; i < nl; i++) {
            int64_t gi = P->map[p * e + i];
            if (gi < 0) continue;
            for (int j = 0; j < nl; j++) {
                int64_t gn = p * e + j, gj = P->map[gn];
                if (gj >= 0) { fe_coo_add(&cK, gi, gj, Ke[i][j]); fe_coo_add(&cM, gi, gj, Me[i][j]); }
                else { int64_t f = -gj - 1; fe_coo_add(&cKc, gi, f, Ke[i][j]); fe_coo_add(&cMc, gi, f, Me[i][j]); }
            }
        }
    }
    /* Robin ends and the u-linear part of NeumannValues */
    for (int side = 0; side < 2 && ok; side++) {
        int64_t node = side ? P->nn - 1 : 0;
        int64_t gi = P->map[node];
        if (gi < 0) continue;
        double xb = side ? P->b : P->a, a2b;
        ok = fe_field_eval(&P->a2, 0, &xb, 1, &a2b);
        if (P->kind[side] == 2 && P->alpha[side] != 0.0)
            fe_coo_add(&cK, gi, gi, (side ? -1.0 : 1.0) * a2b * P->alpha[side] / P->beta[side]);
        for (int k = 0; k < P->nnv && ok; k++) {
            if (!(P->nvside[k] & (side ? 2 : 1))) continue;
            double g1;
            ok = fe_field_eval(&P->nvg1[k], 0, &xb, 1, &g1);
            if (ok && g1 != 0.0) fe_coo_add(&cK, gi, gi, P->nvs[k] * g1);
        }
    }
    free(qx); free(va2); free(va2p); free(va1); free(va0);
    if (ok) { fe_csr(&cK, K, true); fe_csr(&cM, M, true); fe_csr(&cKc, Kc, false); fe_csr(&cMc, Mc, false); }
    free(cK.r); free(cK.c); free(cK.v); free(cM.r); free(cM.c); free(cM.v);
    free(cKc.r); free(cKc.c); free(cKc.v); free(cMc.r); free(cMc.c); free(cMc.v);
    return ok;
}

/* the source part of the load at time t: -(Int r0 phi + NV g0 + Robin/Neumann rho terms) */
typedef struct { FeProb* P; double* qx; double* vr; } FeCtx;
static bool fe_source(void* ctx, double t, double* F) {
    FeCtx* C = (FeCtx*)ctx; FeProb* P = C->P;
    int p = P->order, nl = p + 1;
    memset(F, 0, sizeof(double) * (size_t)P->nfree);
    int64_t nq = P->ne * 5;
    if (!(P->r0.is_const && P->r0.c == 0.0)) {
        if (!fe_field_eval(&P->r0, t, C->qx, (size_t)nq, C->vr)) return false;
        for (int64_t e = 0; e < P->ne; e++) {
            double L = P->x[p * e + p] - P->x[p * e];
            for (int q = 0; q < 5; q++) {
                double N[3], dN[3]; fe_shape(p, GLX[q], N, dN);
                for (int i = 0; i < nl; i++) {
                    int64_t gi = P->map[p * e + i];
                    if (gi >= 0) F[gi] -= GLW[q] * L * C->vr[e * 5 + q] * N[i];
                }
            }
        }
    }
    for (int side = 0; side < 2; side++) {
        int64_t gi = P->map[side ? P->nn - 1 : 0];
        if (gi < 0) continue;
        double xb = side ? P->b : P->a, a2b;
        if (!fe_field_eval(&P->a2, 0, &xb, 1, &a2b)) return false;
        if (P->kind[side] == 2) {
            double rho;
            if (!fe_field_eval(&P->rho[side], t, &xb, 1, &rho)) return false;
            /* B = +-a2 u' with u' = -(alpha u + rho)/beta; F = -B */
            F[gi] += (side ? 1.0 : -1.0) * a2b * rho / P->beta[side];
        }
        for (int k = 0; k < P->nnv; k++) {
            if (!(P->nvside[k] & (side ? 2 : 1))) continue;
            double g0;
            if (!fe_field_eval(&P->nvg0[k], t, &xb, 1, &g0)) return false;
            F[gi] -= P->nvs[k] * g0;
        }
    }
    return true;
}

static bool fe_fixed(void* ctx, double t, double* g, double* gd, double* gdd) {
    FeProb* P = ((FeCtx*)ctx)->P;
    for (int64_t f = 0; f < P->nfix; f++) {
        int side = P->fixnode[f] == 0 ? 0 : 1;
        double xb = side ? P->b : P->a;
        if (!fe_field_eval(&P->g[side], t, &xb, 1, &g[f])) return false;
        if (gd && !fe_field_eval(&P->gd[side], t, &xb, 1, &gd[f])) return false;
        if (gdd && !fe_field_eval(&P->gdd[side], t, &xb, 1, &gdd[f])) return false;
    }
    return true;
}

static Expr* fe_rule(FeProb* P, Expr* ifun) {
    Expr* lhs;
    if (P->applied) {
        Expr* a1[2]; Expr* a2[2];
        if (P->nv == 2) { a1[0] = expr_new_symbol(P->tv); a2[0] = expr_new_symbol(P->tv); }
        a1[P->nv - 1] = expr_new_symbol(P->xv); a2[P->nv - 1] = expr_new_symbol(P->xv);
        lhs = expr_new_function(expr_new_symbol(P->u), a1, (size_t)P->nv);
        ifun = expr_new_function(ifun, a2, (size_t)P->nv);
    } else lhs = expr_new_symbol(P->u);
    Expr* rule = nd_call2(SYM_Rule, lhs, ifun);
    Expr* inner = expr_new_function(expr_new_symbol(SYM_List), &rule, 1);
    return expr_new_function(expr_new_symbol(SYM_List), &inner, 1);
}

Expr* fem1d_solve(Expr* eqs, Expr* uspec, Expr* trange, const char* xvar, double a, double b,
                  Expr** opts, size_t nopt, bool* declined) {
    *declined = true;
    FeProb P; memset(&P, 0, sizeof P);
    P.xv = xvar; P.a = a; P.b = b; P.nv = trange ? 2 : 1;
    double t0 = 0, t1 = 0;
    if (trange) {
        if (!head_is(trange, SYM_List) || trange->data.function.arg_count != 3 || trange->data.function.args[0]->type != EXPR_SYMBOL
            || !nd_eval_to_double(trange->data.function.args[1], numeric_machine_spec(), &t0)
            || !nd_eval_to_double(trange->data.function.args[2], numeric_machine_spec(), &t1)) return NULL;
        P.tv = trange->data.function.args[0]->data.symbol.name;
    }
    Expr* u = uspec;
    if (head_is(u, SYM_List) && u->data.function.arg_count == 1) u = u->data.function.args[0];
    if (u->type == EXPR_SYMBOL) P.u = u->data.symbol.name;
    else if (u->type == EXPR_FUNCTION && u->data.function.head->type == EXPR_SYMBOL && (int)u->data.function.arg_count == P.nv) {
        P.u = u->data.function.head->data.symbol.name; P.applied = true;
    } else return NULL;
    const char* DC = intern_symbol("DirichletCondition"); const char* NV = intern_symbol("NeumannValue");
    size_t neq = head_is(eqs, SYM_List) ? eqs->data.function.arg_count : 1;
    Expr* pde = NULL;
    bool ok = true;
    Expr* res = NULL;
    double tol = 1e-9 * (fabs(a) + fabs(b) + 1.0);
    Expr* syms[5] = { expr_new_symbol(intern_symbol("NDSolve`FEM`U")), expr_new_symbol(intern_symbol("NDSolve`FEM`Ux")),
                      expr_new_symbol(intern_symbol("NDSolve`FEM`Uxx")), expr_new_symbol(intern_symbol("NDSolve`FEM`Ut")),
                      expr_new_symbol(intern_symbol("NDSolve`FEM`Utt")) };
    Expr* dcs[4]; int ndc = 0;
    for (size_t i = 0; i < neq && ok; i++) {
        Expr* e = head_is(eqs, SYM_List) ? eqs->data.function.args[i] : eqs;
        if (head_is(e, DC) && e->data.function.arg_count == 2) { if (ndc < 4) dcs[ndc++] = e; else ok = false; continue; }
        if (!head_is(e, SYM_Equal) || e->data.function.arg_count != 2) { ok = false; break; }
        FeAppRec ap[32]; int na = 0;
        fe_collect(&P, e, ap, &na, 32);
        if (na == 0) { ok = false; break; }
        /* where the applications are evaluated */
        int interior = 0, atx = -1; bool ic = false; double xv;
        for (int k = 0; k < na && ok; k++) {
            const Expr* xa = ap[k].args[P.nv - 1];
            bool tsym = P.nv == 1 || (ap[k].args[0]->type == EXPR_SYMBOL && ap[k].args[0]->data.symbol.name == P.tv);
            if (xa->type == EXPR_SYMBOL && xa->data.symbol.name == P.xv) {
                if (tsym) interior++;
                else ic = true;
            } else if (nd_eval_to_double((Expr*)xa, numeric_machine_spec(), &xv) && tsym) {
                int side = fabs(xv - a) <= tol ? 0 : fabs(xv - b) <= tol ? 1 : -1;
                if (side < 0 || (atx >= 0 && atx != side)) ok = false;
                atx = side;
            } else ok = false;
        }
        if (!ok) break;
        if (interior) { if (pde || ic || atx >= 0) { ok = false; break; } pde = e; continue; }
        Expr* L = e->data.function.args[0]; Expr* R = e->data.function.args[1];
        if (ic) {
            int ot, ox; const Expr* ar[2];
            Expr* val = NULL;
            if (fe_app(&P, L, &ot, &ox, ar) && !fe_contains(R, P.u)) val = R;
            else if (fe_app(&P, R, &ot, &ox, ar) && !fe_contains(L, P.u)) val = L;
            if (!val || ox != 0 || ot > 1 || P.ic[ot]) { ok = false; break; }
            P.ic[ot] = expr_copy(val);
            continue;
        }
        /* an end condition alpha u + beta u' + rho == 0 */
        int side = atx;
        if (P.kind[side]) { ok = false; break; }
        Expr* r = nd_call2(SYM_Subtract, expr_copy(L), expr_copy(R));
        Expr* lits[32]; Expr* subs[32]; int nl = 0;
        for (int k = 0; k < na; k++) {
            if (ap[k].ot != 0 || ap[k].ox > 1) { ok = false; break; }
            lits[nl] = expr_copy((Expr*)ap[k].node); subs[nl] = expr_copy(syms[ap[k].ox]); nl++;
        }
        Expr* r2 = ok ? nd_replace_all(r, lits, subs, (size_t)nl) : (expr_free(r), NULL);
        for (int k = 0; k < nl; k++) { expr_free(lits[k]); expr_free(subs[k]); }
        if (!ok || !r2) { expr_free(r2); ok = false; break; }
        Expr* ca = fe_D(r2, syms[0]); Expr* cb = fe_D(r2, syms[1]);
        Expr* zl[2] = { syms[0], syms[1] }; Expr* z = expr_new_integer(0); Expr* zs[2] = { z, z };
        Expr* cr = nd_replace_all(expr_copy(r2), zl, zs, 2);
        expr_free(z); expr_free(r2);
        double al, be;
        bool lin = ca && cb && nd_eval_to_double(ca, numeric_machine_spec(), &al) && nd_eval_to_double(cb, numeric_machine_spec(), &be)
                   && !fe_contains(cr, P.u) && !fe_contains(cr, P.xv) && (al != 0 || be != 0);
        expr_free(ca); expr_free(cb);
        if (!lin) { expr_free(cr); ok = false; break; }
        if (be == 0.0) {   /* Dirichlet: u = -rho/alpha */
            Expr* gv = eval_and_free(nd_call2(SYM_Times, expr_new_real(-1.0 / al), cr));
            P.kind[side] = 1; fe_field_init(&P.g[side], gv, P.tv, P.xv);
            expr_free(gv);
        } else { P.kind[side] = 2; P.alpha[side] = al; P.beta[side] = be; fe_field_init(&P.rho[side], cr, P.tv, P.xv); expr_free(cr); }
    }
    /* DirichletCondition[u[..] == g, pred]: the ends where pred holds */
    for (int k = 0; k < ndc && ok; k++) {
        Expr* eq = dcs[k]->data.function.args[0];
        if (!head_is(eq, SYM_Equal) || eq->data.function.arg_count != 2) { ok = false; break; }
        int ot, ox; const Expr* ar[2]; Expr* val = NULL;
        if (fe_app(&P, eq->data.function.args[0], &ot, &ox, ar) && ot == 0 && ox == 0) val = eq->data.function.args[1];
        else if (fe_app(&P, eq->data.function.args[1], &ot, &ox, ar) && ot == 0 && ox == 0) val = eq->data.function.args[0];
        if (!val || fe_contains(val, P.u)) { ok = false; break; }
        for (int side = 0; side < 2; side++) {
            if (P.kind[side]) continue;
            Expr* xl = expr_new_symbol(P.xv); Expr* xs = expr_new_real(side ? b : a);
            Expr* pv = nd_replace_all(expr_copy(dcs[k]->data.function.args[1]), &xl, &xs, 1);
            Expr* vv = nd_replace_all(expr_copy(val), &xl, &xs, 1);
            expr_free(xl); expr_free(xs);
            if (pv && pv->type == EXPR_SYMBOL && pv->data.symbol.name == SYM_True) {
                P.kind[side] = 1; fe_field_init(&P.g[side], vv, P.tv, P.xv);
            }
            expr_free(pv); expr_free(vv);
        }
    }
    if (!ok || !pde) goto out;
    {
        /* the PDE residual: NeumannValue terms, then the derivatives, symbolised */
        Expr* R = eval_and_free(nd_call2(SYM_Subtract, expr_copy(pde->data.function.args[0]), expr_copy(pde->data.function.args[1])));
        Expr* nvs[FE_MAXNV]; int nnv = 0;
        fe_collect_nv(R, NV, nvs, &nnv);
        Expr* nvsym[FE_MAXNV]; Expr* nvlit[FE_MAXNV];
        for (int k = 0; k < nnv; k++) {
            char nm[40]; snprintf(nm, sizeof nm, "NDSolve`FEM`nv1d%d", k);
            nvsym[k] = expr_new_symbol(intern_symbol(nm)); nvlit[k] = expr_copy(nvs[k]);
        }
        Expr* Rn = nnv ? nd_replace_all(expr_copy(R), nvlit, nvsym, (size_t)nnv) : expr_copy(R);
        Expr* Rs = fe_symbolize(&P, Rn, syms, &ok);
        expr_free(Rn);
        Expr* co[5] = { NULL };
        for (int k = 0; k < 5 && ok; k++) {
            co[k] = fe_D(Rs, syms[k]);
            for (int j = 0; j < 5; j++) if (!co[k] || fe_contains(co[k], syms[j]->data.symbol.name)) ok = false;
            for (int j = 0; j < nnv; j++) if (fe_contains(co[k], nvsym[j]->data.symbol.name)) ok = false;
            if (P.tv && fe_contains(co[k], P.tv)) ok = false;
        }
        Expr* zero = expr_new_integer(0);
        Expr* zl[5 + FE_MAXNV]; Expr* zs[5 + FE_MAXNV];
        for (int k = 0; k < 5; k++) { zl[k] = syms[k]; zs[k] = zero; }
        for (int k = 0; k < nnv; k++) { zl[5 + k] = nvsym[k]; zs[5 + k] = zero; }
        Expr* r0 = ok ? nd_replace_all(expr_copy(Rs), zl, zs, (size_t)(5 + nnv)) : NULL;
        if (ok && fe_contains(r0, P.u)) ok = false;
        double m1 = 0, m2 = 0;
        if (ok && !(nd_eval_to_double(co[3], numeric_machine_spec(), &m1) && nd_eval_to_double(co[4], numeric_machine_spec(), &m2))) ok = false;
        if (ok && !trange && (m1 != 0 || m2 != 0)) ok = false;
        if (ok && trange && m1 == 0 && m2 == 0) ok = false;
        if (ok) {
            P.m1 = m1; P.m2 = m2;
            fe_field_init(&P.a0, co[0], NULL, P.xv); fe_field_init(&P.a1, co[1], NULL, P.xv);
            fe_field_init(&P.a2, co[2], NULL, P.xv);
            Expr* xs = expr_new_symbol(P.xv);
            Expr* d2 = fe_D(co[2], xs); expr_free(xs);
            fe_field_init(&P.a2p, d2, NULL, P.xv); expr_free(d2);
            fe_field_init(&P.r0, r0, P.tv, P.xv);
            double a2v;
            /* elliptic in x */
            if (!(P.a2.is_const ? P.a2.c != 0 : true)) ok = false;
            (void)a2v;
        }
        for (int k = 0; k < nnv && ok; k++) {
            Expr* sk = fe_D(Rs, nvsym[k]);
            double s;
            if (!sk || !nd_eval_to_double(sk, numeric_machine_spec(), &s) || nvs[k]->data.function.arg_count != 2) ok = false;
            expr_free(sk);
            if (!ok) break;
            /* g = g0 + g1 u at the boundary */
            Expr* gsym = expr_copy(nvs[k]->data.function.args[0]);
            FeAppRec ap[8]; int na = 0;
            fe_collect(&P, gsym, ap, &na, 8);
            Expr* lits[8]; Expr* subs[8]; int nl = 0;
            for (int j = 0; j < na; j++) {
                if (ap[j].ot || ap[j].ox) { ok = false; break; }
                lits[nl] = expr_copy((Expr*)ap[j].node); subs[nl] = expr_copy(syms[0]); nl++;
            }
            Expr* g2 = ok ? nd_replace_all(gsym, lits, subs, (size_t)nl) : (expr_free(gsym), NULL);
            for (int j = 0; j < nl; j++) { expr_free(lits[j]); expr_free(subs[j]); }
            if (!ok) { expr_free(g2); break; }
            Expr* g1 = fe_D(g2, syms[0]);
            Expr* g0 = nd_replace_all(expr_copy(g2), &syms[0], &zero, 1);
            expr_free(g2);
            if (fe_contains(g1, syms[0]->data.symbol.name)) { expr_free(g1); expr_free(g0); ok = false; break; }
            P.nvs[k] = s;
            fe_field_init(&P.nvg0[k], g0, P.tv, P.xv); fe_field_init(&P.nvg1[k], g1, P.tv, P.xv);
            expr_free(g0); expr_free(g1);
            P.nvpred[k] = expr_copy(nvs[k]->data.function.args[1]);
            int mask = 0;
            for (int side = 0; side < 2; side++) {
                Expr* xl = expr_new_symbol(P.xv); Expr* xb = expr_new_real(side ? b : a);
                Expr* pv = nd_replace_all(expr_copy(P.nvpred[k]), &xl, &xb, 1);
                if (pv && pv->type == EXPR_SYMBOL && pv->data.symbol.name == SYM_True) mask |= side ? 2 : 1;
                expr_free(pv); expr_free(xl); expr_free(xb);
            }
            P.nvside[k] = mask;
            P.nnv = k + 1;
        }
        expr_free(zero);
        for (int k = 0; k < 5; k++) expr_free(co[k]);
        for (int k = 0; k < nnv; k++) { expr_free(nvsym[k]); expr_free(nvlit[k]); }
        expr_free(r0); expr_free(Rs); expr_free(R);
    }
    if (!ok) goto out;
    if (trange && (!P.ic[0] || (P.m2 != 0 && !P.ic[1]))) goto out;

    /* ---- committed ---- */
    *declined = false;
    {
        long ne = 100; int order = 2;
        for (size_t i = 0; i < nopt; i++) {
            const Expr* mc = fe_find(opts[i], "MaxCellMeasure");
            double v;
            if (mc && nd_eval_to_double((Expr*)mc, numeric_machine_spec(), &v) && v > 0) {
                double q = ceil((b - a) / v - 1e-9);
                ne = q < 1 ? 1 : q > 1e6 ? 1000000 : (long)q;
            }
            const Expr* mo = fe_find(opts[i], "MeshOrder");
            if (mo && nd_eval_to_double((Expr*)mo, numeric_machine_spec(), &v) && (v == 1 || v == 2)) order = (int)v;
        }
        P.order = order; P.ne = ne; P.nn = (int64_t)order * ne + 1;
        P.x = malloc(sizeof(double) * (size_t)P.nn);
        for (int64_t i = 0; i < P.nn; i++) P.x[i] = a + (b - a) * (double)i / (double)(P.nn - 1);
        P.x[P.nn - 1] = b;
        P.map = malloc(sizeof(int64_t) * (size_t)P.nn);
        int64_t nf = 0;
        for (int64_t i = 0; i < P.nn; i++) {
            bool fixed = (i == 0 && P.kind[0] == 1) || (i == P.nn - 1 && P.kind[1] == 1);
            if (fixed) { P.fixnode[P.nfix] = i; P.map[i] = -(P.nfix + 1); P.nfix++; }
            else P.map[i] = nf++;
        }
        P.nfree = nf;
        for (int s = 0; s < 2; s++) if (P.kind[s] == 1 && trange) {
            Expr* ts = expr_new_symbol(P.tv);
            Expr* g1 = fe_D(P.g[s].e, ts); Expr* g2 = fe_D(g1, ts);
            fe_field_init(&P.gd[s], g1, P.tv, P.xv); fe_field_init(&P.gdd[s], g2, P.tv, P.xv);
            expr_free(g1); expr_free(g2); expr_free(ts);
        }
        FeCsr K, M, Kc, Mc;
        memset(&K, 0, sizeof K); memset(&M, 0, sizeof M); memset(&Kc, 0, sizeof Kc); memset(&Mc, 0, sizeof Mc);
        if (!fe_assemble(&P, &K, &M, &Kc, &Mc)) { mth_message("NDSolve", "femfail", "A coefficient did not evaluate to a real number."); goto out; }
        FeCtx C = { &P, malloc(sizeof(double) * (size_t)(P.ne * 5)), malloc(sizeof(double) * (size_t)(P.ne * 5)) };
        for (int64_t e = 0; e < P.ne; e++) {
            double x0 = P.x[order * e], x1 = P.x[order * e + order];
            for (int q = 0; q < 5; q++) C.qx[e * 5 + q] = x0 + GLX[q] * (x1 - x0);
        }
        double* xyf = calloc((size_t)(2 * (nf ? nf : 1)), sizeof(double));
        for (int64_t i = 0; i < P.nn; i++) if (P.map[i] >= 0) xyf[2 * P.map[i]] = P.x[i];
        if (!trange) {
            /* steady: K' U = F - Kc g */
            double* F = malloc(sizeof(double) * (size_t)(nf ? nf : 1));
            double g[2] = { 0, 0 };
            bool sok = fe_source(&C, 0, F) && fe_fixed(&C, 0, g, NULL, NULL);
            for (int64_t i = 0; i < nf && sok; i++)
                for (int64_t q = Kc.rp ? Kc.rp[i] : 0; Kc.rp && q < Kc.rp[i + 1]; q++) F[i] -= Kc.x[q] * g[Kc.ci[q]];
            SpMat Am; memset(&Am, 0, sizeof Am);
            Am.m = Am.n = nf; Am.nnz = K.rp[nf]; Am.rp = K.rp; Am.ci = K.ci; Am.x = K.x;
            SpfStatus st;
            SpFactor* fac = sok && nf > 0 ? spf_factor(&Am, SPF_WANT_LU, &st) : NULL;
            double* U = malloc(sizeof(double) * (size_t)P.nn);
            if (fac && spf_solve(fac, F, F, 1, false)) {
                for (int64_t i = 0; i < P.nn; i++) U[i] = P.map[i] >= 0 ? F[P.map[i]] : g[-P.map[i] - 1];
                double* buf = malloc(sizeof(double) * 2 * (size_t)P.nn);
                for (int64_t i = 0; i < P.nn; i++) { buf[2 * i] = P.x[i]; buf[2 * i + 1] = U[i]; }
                Expr* ifun = interp_from_packed(buf, (size_t)P.nn, 1);
                if (ifun && head_is(ifun, SYM_InterpolatingFunction)) res = fe_rule(&P, ifun);
                else expr_free(ifun);
            } else mth_message("NDSolve", "femfail", "The finite element system is singular (a pure Neumann problem has no unique solution).");
            spf_free(fac); free(F); free(U);
        } else {
            double* U0 = malloc(sizeof(double) * (size_t)(nf ? nf : 1)); double* V0 = calloc((size_t)(nf ? nf : 1), sizeof(double));
            double* xs = malloc(sizeof(double) * (size_t)P.nn); double* vs = malloc(sizeof(double) * (size_t)P.nn);
            FeField icf; fe_field_init(&icf, P.ic[0], P.tv, P.xv);
            bool iok = fe_field_eval(&icf, t0, P.x, (size_t)P.nn, vs);
            fe_field_free(&icf);
            for (int64_t i = 0; i < P.nn; i++) if (P.map[i] >= 0) U0[P.map[i]] = vs[i];
            if (iok && P.m2 != 0 && P.ic[1]) {
                fe_field_init(&icf, P.ic[1], P.tv, P.xv);
                iok = fe_field_eval(&icf, t0, P.x, (size_t)P.nn, vs);
                fe_field_free(&icf);
                for (int64_t i = 0; i < P.nn; i++) if (P.map[i] >= 0) V0[P.map[i]] = vs[i];
            }
            (void)xs;
            FemTimeProblem T; memset(&T, 0, sizeof T);
            T.n = nf; T.Krp = K.rp; T.Kci = K.ci; T.Kx = K.x; T.Mrp = M.rp; T.Mci = M.ci; T.Mx = M.x;
            T.nfix = P.nfix; T.Kcrp = Kc.rp; T.Kcci = Kc.ci; T.Kcx = Kc.x; T.Mcrp = Mc.rp; T.Mcci = Mc.ci; T.Mcx = Mc.x;
            T.xy = xyf; T.symmetric = false; T.torder = P.m2 != 0 ? 2 : 1; T.m1 = P.m1; T.m2 = P.m2;
            T.source = fe_source; T.fixed = fe_fixed; T.ctx = &C;
            T.source_const = !fe_contains(P.r0.e, P.tv);
            for (int k = 0; k < P.nnv; k++) if (fe_contains(P.nvg0[k].e, P.tv)) T.source_const = false;
            for (int s = 0; s < 2; s++) if (P.kind[s] == 2 && fe_contains(P.rho[s].e, P.tv)) T.source_const = false;
            T.fixed_const = true;
            for (int s = 0; s < 2; s++) if (P.kind[s] == 1 && fe_contains(P.g[s].e, P.tv)) T.fixed_const = false;
            T.U0 = U0; T.V0 = V0;
            NdSolution sol;
            if (iok && fem_time_solve(&T, opts, nopt, P.tv, t0, t0 < t1 ? t0 : t1, t0 < t1 ? t1 : t0, &sol)) {
                size_t nt = sol.n, d = sol.d;
                double* buf = malloc(sizeof(double) * 3 * nt * (size_t)P.nn);
                double g[2] = { 0, 0 };
                size_t w = 0;
                for (size_t i = 0; i < nt; i++) {
                    fe_fixed(&C, sol.ts[i], g, NULL, NULL);
                    for (int64_t j = 0; j < P.nn; j++) {
                        double c[2] = { sol.ts[i], P.x[j] };
                        nd_mol_coord_d(c, 2, buf + 3 * w);
                        buf[3 * w + 2] = P.map[j] >= 0 ? sol.Ys[i * d + (size_t)P.map[j]] : g[-P.map[j] - 1];
                        w++;
                    }
                }
                Expr* ifun = interp_from_packed(buf, w, 2);
                if (ifun && head_is(ifun, SYM_InterpolatingFunction)) res = fe_rule(&P, ifun);
                else expr_free(ifun);
                nd_solution_free(&sol);
            } else if (!iok) mth_message("NDSolve", "femfail", "The initial data did not evaluate to real numbers.");
            free(U0); free(V0); free(xs); free(vs);
        }
        free(xyf); free(C.qx); free(C.vr);
        fe_csr_free(&K); fe_csr_free(&M); fe_csr_free(&Kc); fe_csr_free(&Mc);
    }
out:
    for (int k = 0; k < 5; k++) expr_free(syms[k]);
    fe_prob_free(&P);
    return res;
}
