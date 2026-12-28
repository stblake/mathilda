/*
 * nsolve_constraints.c — inequations, inequalities and domain conditions in
 * NSolve (issue #226).  See nsolve_constraints.h for the contract and the
 * tolerance rule.
 *
 * Cost model.  The constraints are classified and numericalised once per
 * NSolve call.  At machine precision each side of each comparison is then a
 * postfix program over complex doubles (NcProg): deciding one solution is a
 * walk over a handful of instructions with a fixed-size stack, no allocation
 * and no evaluator call.  Only a side holding a head the program cannot
 * express (say a Bessel function) is substituted and numericalised through the
 * evaluator, and only that side.  At WorkingPrecision > MachinePrecision every
 * side goes through the evaluator at the working precision -- there the solve
 * itself dominates by orders of magnitude, and the difference a - b must be
 * formed in MPFR to be decided at a tolerance far below double resolution.
 */

#include "nsolve_constraints.h"

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "expr.h"
#include "eval.h"
#include "sym_names.h"
#include "numeric.h"         /* numericalize, numeric_machine_spec */
#include "arithmetic.h"      /* is_rational */
#include "message.h"         /* quiet region around evaluator probes */
#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* ------------------------------------------------------------------ *
 *  Small helpers
 * ------------------------------------------------------------------ */

static bool nc_is_head(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

static bool nc_is_sym(const Expr* e, const char* sym) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == sym;
}

typedef struct { double re, im; } NcCx;

/* Read a numeric Expr (Integer / Real / BigInt / MPFR / Rational / Complex of
 * those) as a complex double.  False for anything symbolic. */
static bool nc_to_cx(const Expr* e, NcCx* out) {
    int64_t n, d;
    out->im = 0.0;
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: out->re = (double)e->data.integer; return true;
        case EXPR_REAL:    out->re = e->data.real;            return true;
        case EXPR_BIGINT:  out->re = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    out->re = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        case EXPR_FUNCTION:
            if (is_rational((Expr*)e, &n, &d) && d != 0) {
                out->re = (double)n / (double)d; return true;
            }
            if (nc_is_head(e, SYM_Complex) && e->data.function.arg_count == 2) {
                NcCx a, b;
                if (nc_to_cx(e->data.function.args[0], &a)
                    && nc_to_cx(e->data.function.args[1], &b)) {
                    out->re = a.re; out->im = b.re; return true;
                }
            }
            return false;
        default: return false;
    }
}

/* ------------------------------------------------------------------ *
 *  Splitting a conjunction into equations and constraints
 * ------------------------------------------------------------------ */

/* Heads that are constraints rather than equations. */
static bool nc_is_constraint(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_Unequal || h == SYM_Less || h == SYM_LessEqual
        || h == SYM_Greater || h == SYM_GreaterEqual || h == SYM_Inequality
        || h == SYM_Element || h == SYM_NotElement || h == SYM_Not
        || h == SYM_Or || h == SYM_Implies || h == SYM_Xor
        || h == SYM_Equivalent || h == SYM_Nand || h == SYM_Nor;
}

static bool nc_is_compound_logic(const Expr* e) {
    return nc_is_head(e, SYM_And) || nc_is_head(e, SYM_Or)
        || nc_is_head(e, SYM_Not) || nc_is_head(e, SYM_Implies)
        || nc_is_head(e, SYM_Xor) || nc_is_head(e, SYM_Equivalent)
        || nc_is_head(e, SYM_Nand) || nc_is_head(e, SYM_Nor)
        || nc_is_head(e, SYM_List);
}

static bool nc_needs_le(const Expr* e, bool in_conj) {
    if (e->type != EXPR_FUNCTION) return false;
    if (nc_is_head(e, SYM_Implies) || nc_is_head(e, SYM_Xor)
        || nc_is_head(e, SYM_Equivalent) || nc_is_head(e, SYM_Nand)
        || nc_is_head(e, SYM_Nor))
        return true;
    if (nc_is_head(e, SYM_Not))
        return e->data.function.arg_count == 1
            && nc_is_compound_logic(e->data.function.args[0]);
    if (nc_is_head(e, SYM_Or)) {
        if (in_conj) return true;
        /* A top-level Or: NSolve splits it, and each branch is looked at again
         * by the NSolve call that branch becomes. */
        return false;
    }
    if (nc_is_head(e, SYM_And) || nc_is_head(e, SYM_List)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (nc_needs_le(e->data.function.args[i], true)) return true;
    }
    return false;
}

bool nsolve_needs_logical_expand(const Expr* e) {
    return e && nc_needs_le(e, false);
}

typedef struct { Expr** v; size_t n, cap; } NcVec;

static void nc_push(NcVec* v, Expr* e) {
    if (v->n == v->cap) {
        v->cap = v->cap ? 2 * v->cap : 4;
        v->v = realloc(v->v, sizeof(Expr*) * v->cap);
    }
    v->v[v->n++] = e;
}

/* Returns false on a False conjunct. */
static bool nc_split_rec(const Expr* e, NcVec* eqs, NcVec* cons) {
    if (nc_is_head(e, SYM_And) || nc_is_head(e, SYM_List)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!nc_split_rec(e->data.function.args[i], eqs, cons)) return false;
        return true;
    }
    if (nc_is_sym(e, SYM_True)) return true;
    if (nc_is_sym(e, SYM_False)) return false;
    if (nc_is_constraint(e)) nc_push(cons, expr_copy((Expr*)e));
    else                     nc_push(eqs, expr_copy((Expr*)e));
    return true;
}

/* Cheap pre-scan: does the conjunction hold a constraint (or a False) at all?
 * The pure-equation path pays only for this walk. */
static bool nc_has_constraint(const Expr* e) {
    if (nc_is_head(e, SYM_And) || nc_is_head(e, SYM_List)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (nc_has_constraint(e->data.function.args[i])) return true;
        return false;
    }
    return nc_is_constraint(e) || nc_is_sym(e, SYM_False) || nc_is_sym(e, SYM_True);
}

int nsolve_split_system(const Expr* e, Expr** eqs_out, Expr*** cons_out, size_t* ncons_out) {
    if (!e || !nc_has_constraint(e)) return 0;
    NcVec eqs = { NULL, 0, 0 }, cons = { NULL, 0, 0 };
    if (!nc_split_rec(e, &eqs, &cons)) {
        for (size_t i = 0; i < eqs.n; i++) expr_free(eqs.v[i]);
        for (size_t i = 0; i < cons.n; i++) expr_free(cons.v[i]);
        free(eqs.v); free(cons.v);
        return -1;
    }
    if (cons.n == 0) {
        /* Only True conjuncts were seen: the equations are the system. */
        for (size_t i = 0; i < eqs.n; i++) expr_free(eqs.v[i]);
        free(eqs.v); free(cons.v);
        return 0;
    }
    if (eqs.n == 0)      *eqs_out = NULL;
    else if (eqs.n == 1) *eqs_out = eqs.v[0];
    else                 *eqs_out = expr_new_function(expr_new_symbol(SYM_And), eqs.v, eqs.n);
    free(eqs.v);
    *cons_out = cons.v;
    *ncons_out = cons.n;
    return 1;
}

/* ------------------------------------------------------------------ *
 *  Postfix programs over complex doubles
 * ------------------------------------------------------------------ */

enum {
    OP_CONST, OP_VAR, OP_ADD, OP_MUL, OP_POWI, OP_POW, OP_SQRT,
    OP_EXP, OP_LOG, OP_SIN, OP_COS, OP_TAN, OP_SINH, OP_COSH, OP_TANH,
    OP_ABS, OP_RE, OP_IM
};

#define NC_MAX_STACK 48

typedef struct { int op; long arg; double re, im; } NcIns;
typedef struct { NcIns* code; int n, cap; int depth, maxdepth; } NcProg;

static void prog_emit(NcProg* p, int op, long arg, double re, double im, int dstack) {
    if (p->n == p->cap) {
        p->cap = p->cap ? 2 * p->cap : 16;
        p->code = realloc(p->code, sizeof(NcIns) * (size_t)p->cap);
    }
    NcIns* in = &p->code[p->n++];
    in->op = op; in->arg = arg; in->re = re; in->im = im;
    p->depth += dstack;
    if (p->depth > p->maxdepth) p->maxdepth = p->depth;
}

struct NsCons;
static int cons_var_index(const struct NsCons* c, const char* name);

static bool prog_compile(NcProg* p, const Expr* e, const struct NsCons* c) {
    NcCx v;
    if (p->maxdepth > NC_MAX_STACK) return false;
    if (nc_to_cx(e, &v)) { prog_emit(p, OP_CONST, 0, v.re, v.im, +1); return true; }
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        int k = cons_var_index(c, s);
        if (k >= 0) { prog_emit(p, OP_VAR, k, 0, 0, +1); return true; }
        if (s == SYM_Pi) { prog_emit(p, OP_CONST, 0, 3.14159265358979323846, 0, +1); return true; }
        if (s == SYM_E)  { prog_emit(p, OP_CONST, 0, 2.71828182845904523536, 0, +1); return true; }
        if (s == SYM_I)  { prog_emit(p, OP_CONST, 0, 0, 1, +1); return true; }
        return false;
    }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    if ((h == SYM_Plus || h == SYM_Times) && n >= 1) {
        for (size_t i = 0; i < n; i++) if (!prog_compile(p, a[i], c)) return false;
        if (n > 1) prog_emit(p, h == SYM_Plus ? OP_ADD : OP_MUL, (long)n, 0, 0, 1 - (int)n);
        return true;
    }
    if (h == SYM_Power && n == 2) {
        if (!prog_compile(p, a[0], c)) return false;
        double ex;
        if (a[1]->type == EXPR_INTEGER && a[1]->data.integer >= -1048576
            && a[1]->data.integer <= 1048576) {
            prog_emit(p, OP_POWI, (long)a[1]->data.integer, 0, 0, 0);
            return true;
        }
        if (a[1]->type == EXPR_REAL) {
            ex = a[1]->data.real;
            if (ex == 0.5) { prog_emit(p, OP_SQRT, 0, 0, 0, 0); return true; }
            if (ex == floor(ex) && fabs(ex) <= 1048576.0) {
                prog_emit(p, OP_POWI, (long)ex, 0, 0, 0); return true;
            }
        }
        if (!prog_compile(p, a[1], c)) return false;
        prog_emit(p, OP_POW, 0, 0, 0, -1);
        return true;
    }
    if (n == 1) {
        int op = -1;
        if      (h == SYM_Sqrt) op = OP_SQRT;
        else if (h == SYM_Exp)  op = OP_EXP;
        else if (h == SYM_Log)  op = OP_LOG;
        else if (h == SYM_Sin)  op = OP_SIN;
        else if (h == SYM_Cos)  op = OP_COS;
        else if (h == SYM_Tan)  op = OP_TAN;
        else if (h == SYM_Sinh) op = OP_SINH;
        else if (h == SYM_Cosh) op = OP_COSH;
        else if (h == SYM_Tanh) op = OP_TANH;
        else if (h == SYM_Abs)  op = OP_ABS;
        else if (h == SYM_Re)   op = OP_RE;
        else if (h == SYM_Im)   op = OP_IM;
        if (op < 0) return false;
        if (!prog_compile(p, a[0], c)) return false;
        prog_emit(p, op, 0, 0, 0, 0);
        return true;
    }
    return false;
}

/* Complex helpers (no <complex.h>: C99's is optional and absent on MSVC). */
static NcCx cx_mul(NcCx a, NcCx b) {
    NcCx r = { a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re };
    return r;
}
static NcCx cx_div(NcCx a, NcCx b) {
    double den = b.re * b.re + b.im * b.im;
    NcCx r = { (a.re * b.re + a.im * b.im) / den, (a.im * b.re - a.re * b.im) / den };
    return r;
}
static NcCx cx_exp(NcCx a) {
    double m = exp(a.re);
    NcCx r = { m * cos(a.im), m * sin(a.im) };
    return r;
}
static NcCx cx_log(NcCx a) {
    NcCx r = { log(hypot(a.re, a.im)), atan2(a.im, a.re) };
    return r;
}
static NcCx cx_sqrt(NcCx a) {
    NcCx r;
    if (a.im == 0.0) {
        if (a.re >= 0.0) { r.re = sqrt(a.re); r.im = 0.0; }
        else             { r.re = 0.0; r.im = sqrt(-a.re); }
        return r;
    }
    double m = hypot(a.re, a.im);
    double t = sqrt(0.5 * (m + fabs(a.re)));
    if (a.re >= 0.0) { r.re = t; r.im = a.im / (2.0 * t); }
    else             { r.re = fabs(a.im) / (2.0 * t); r.im = a.im < 0 ? -t : t; }
    return r;
}
static NcCx cx_powi(NcCx b, long k) {
    NcCx r = { 1.0, 0.0 };
    bool inv = k < 0;
    unsigned long u = inv ? (unsigned long)(-k) : (unsigned long)k;
    if (b.im == 0.0) {
        /* Real base: pow() is exact-rounded for the common integer cases. */
        r.re = pow(b.re, (double)u);
    } else {
        while (u) {
            if (u & 1UL) r = cx_mul(r, b);
            b = cx_mul(b, b);
            u >>= 1;
        }
    }
    if (inv) { NcCx one = { 1.0, 0.0 }; r = cx_div(one, r); }
    return r;
}

static bool prog_eval(const NcProg* p, const NcCx* vals, const unsigned char* have,
                      NcCx* out, bool* missing) {
    NcCx st[NC_MAX_STACK + 2];
    int sp = 0;
    for (int i = 0; i < p->n; i++) {
        const NcIns* in = &p->code[i];
        switch (in->op) {
            case OP_CONST: st[sp].re = in->re; st[sp].im = in->im; sp++; break;
            case OP_VAR:
                if (!have[in->arg]) { *missing = true; return false; }
                st[sp++] = vals[in->arg];
                break;
            case OP_ADD: {
                long k = in->arg; NcCx s = st[sp - k];
                for (long j = 1; j < k; j++) { s.re += st[sp - k + j].re; s.im += st[sp - k + j].im; }
                sp -= (int)k; st[sp++] = s;
                break;
            }
            case OP_MUL: {
                long k = in->arg; NcCx s = st[sp - k];
                for (long j = 1; j < k; j++) s = cx_mul(s, st[sp - k + j]);
                sp -= (int)k; st[sp++] = s;
                break;
            }
            case OP_POWI: st[sp - 1] = cx_powi(st[sp - 1], in->arg); break;
            case OP_POW: {
                NcCx b = st[sp - 2], ex = st[sp - 1];
                sp -= 2;
                NcCx r;
                if (b.re == 0.0 && b.im == 0.0) {
                    if (ex.re > 0.0) { r.re = 0.0; r.im = 0.0; }
                    else return false;                     /* 0^0, 0^-a: undefined */
                } else if (b.im == 0.0 && b.re > 0.0 && ex.im == 0.0) {
                    r.re = pow(b.re, ex.re); r.im = 0.0;
                } else {
                    r = cx_exp(cx_mul(ex, cx_log(b)));      /* principal branch */
                }
                st[sp++] = r;
                break;
            }
            case OP_SQRT: st[sp - 1] = cx_sqrt(st[sp - 1]); break;
            case OP_EXP:  st[sp - 1] = cx_exp(st[sp - 1]); break;
            case OP_LOG:
                if (st[sp - 1].re == 0.0 && st[sp - 1].im == 0.0) return false;
                st[sp - 1] = cx_log(st[sp - 1]);
                break;
            case OP_SIN: case OP_COS: case OP_TAN: {
                double x = st[sp - 1].re, y = st[sp - 1].im;
                NcCx s = { sin(x) * cosh(y),  cos(x) * sinh(y) };
                NcCx c = { cos(x) * cosh(y), -sin(x) * sinh(y) };
                st[sp - 1] = in->op == OP_SIN ? s : in->op == OP_COS ? c : cx_div(s, c);
                break;
            }
            case OP_SINH: case OP_COSH: case OP_TANH: {
                double x = st[sp - 1].re, y = st[sp - 1].im;
                NcCx s = { sinh(x) * cos(y), cosh(x) * sin(y) };
                NcCx c = { cosh(x) * cos(y), sinh(x) * sin(y) };
                st[sp - 1] = in->op == OP_SINH ? s : in->op == OP_COSH ? c : cx_div(s, c);
                break;
            }
            case OP_ABS: st[sp - 1].re = hypot(st[sp - 1].re, st[sp - 1].im); st[sp - 1].im = 0.0; break;
            case OP_RE:  st[sp - 1].im = 0.0; break;
            case OP_IM:  st[sp - 1].re = st[sp - 1].im; st[sp - 1].im = 0.0; break;
            default: return false;
        }
    }
    if (sp != 1) return false;
    *out = st[0];
    return isfinite(out->re) && isfinite(out->im);
}

static void prog_free(NcProg* p) {
    if (!p) return;
    free(p->code);
    free(p);
}

/* ------------------------------------------------------------------ *
 *  The compiled constraint set
 * ------------------------------------------------------------------ */

typedef enum {
    NK_LT, NK_LE, NK_GT, NK_GE, NK_EQ, NK_NE,   /* a OP b                       */
    NK_REAL, NK_INT, NK_NOTREAL, NK_NOTINT       /* a in / not in a domain       */
} NcKind;

typedef struct {
    NcKind  kind;
    Expr*   a;      /* side expressions: machine-numericalised at machine      */
    Expr*   b;      /* precision, exact otherwise; b NULL for a domain atom    */
    NcProg* pa;     /* compiled sides (machine precision only), NULL = evaluator */
    NcProg* pb;
} NcAtom;

struct NsCons {
    NcAtom*        atoms;
    size_t         n, cap;
    size_t         nvar;
    const char**   names;     /* interned variable names                        */
    unsigned char* var_real;  /* variable shown real by some constraint         */
    bool           want_machine;
    long           bits;
    double         tol;       /* 2^(-bits/2)                                    */
};

static int cons_var_index(const struct NsCons* c, const char* name) {
    for (size_t i = 0; i < c->nvar; i++)
        if (c->names[i] == name) return (int)i;
    return -1;
}

static bool nc_is_constant_symbol(const char* s) {
    return s == SYM_Pi || s == SYM_E || s == SYM_I || s == SYM_Degree
        || s == SYM_EulerGamma || s == SYM_GoldenRatio || s == SYM_Catalan
        || s == SYM_Glaisher || s == SYM_Khinchin;
}

/* Every symbol in an argument position of `e` is a variable or a numeric
 * constant (heads are function names, not unknowns). */
static bool nc_only_vars(const Expr* e, const NsCons* c) {
    if (e->type == EXPR_SYMBOL)
        return cons_var_index(c, e->data.symbol.name) >= 0
            || nc_is_constant_symbol(e->data.symbol.name);
    if (e->type == EXPR_FUNCTION) {
        if (e->data.function.head->type != EXPR_SYMBOL) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!nc_only_vars(e->data.function.args[i], c)) return false;
    }
    return true;
}

/* Mark the variables that occur ALGEBRAICALLY in `e` as real.  Below Re, Im,
 * Abs, Arg and Conjugate a variable is a complex one (Im[x] > 0 asks for the
 * roots in the upper half plane, not for real ones). */
static void nc_mark_real(const Expr* e, NsCons* c) {
    if (e->type == EXPR_SYMBOL) {
        int k = cons_var_index(c, e->data.symbol.name);
        if (k >= 0) c->var_real[k] = 1;
        return;
    }
    if (nc_is_head(e, SYM_Re) || nc_is_head(e, SYM_Im) || nc_is_head(e, SYM_Abs)
        || nc_is_head(e, SYM_Arg) || nc_is_head(e, SYM_Conjugate))
        return;
    if (e->type == EXPR_FUNCTION)
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            nc_mark_real(e->data.function.args[i], c);
}

static NumericSpec nc_spec(const NsCons* c) {
    NumericSpec s = numeric_machine_spec();
#ifdef USE_MPFR
    if (!c->want_machine) { s.mode = NUMERIC_MODE_MPFR; s.bits = c->bits; }
#else
    (void)c;
#endif
    return s;
}

/* Prepare one side: numericalised once at machine precision (constants
 * folded) and compiled, or kept exact at arbitrary precision. */
static void nc_side(NsCons* c, const Expr* side, Expr** out, NcProg** prog) {
    *prog = NULL;
    if (!c->want_machine) { *out = expr_copy((Expr*)side); return; }
    /* A machine number or a variable is its own numericalisation: skip the
     * evaluator round trip for the common x > 0. */
    Expr* n = (side->type == EXPR_INTEGER || side->type == EXPR_REAL
               || (side->type == EXPR_SYMBOL && cons_var_index(c, side->data.symbol.name) >= 0))
        ? expr_copy((Expr*)side)
        : eval_and_free(numericalize(side, numeric_machine_spec()));
    *out = n;
    NcProg* p = calloc(1, sizeof(NcProg));
    if (prog_compile(p, n, c) && p->n > 0 && p->maxdepth <= NC_MAX_STACK) *prog = p;
    else prog_free(p);
}

static void nc_add_atom(NsCons* c, NcKind k, const Expr* a, const Expr* b) {
    if (c->n == c->cap) {
        c->cap = c->cap ? 2 * c->cap : 8;
        c->atoms = realloc(c->atoms, sizeof(NcAtom) * c->cap);
    }
    NcAtom* at = &c->atoms[c->n++];
    at->kind = k; at->a = NULL; at->b = NULL; at->pa = NULL; at->pb = NULL;
    nc_side(c, a, &at->a, &at->pa);
    if (b) nc_side(c, b, &at->b, &at->pb);
    if (k == NK_LT || k == NK_LE || k == NK_GT || k == NK_GE) {
        nc_mark_real(a, c);
        nc_mark_real(b, c);
    }
}

static int nc_rel_kind(const Expr* op) {
    if (op->type != EXPR_SYMBOL) return -1;
    const char* s = op->data.symbol.name;
    if (s == SYM_Less)         return NK_LT;
    if (s == SYM_LessEqual)    return NK_LE;
    if (s == SYM_Greater)      return NK_GT;
    if (s == SYM_GreaterEqual) return NK_GE;
    if (s == SYM_Equal)        return NK_EQ;
    if (s == SYM_Unequal)      return NK_NE;
    return -1;
}

/* Add the atoms of one constraint; false when it cannot be decided
 * numerically. */
static bool nc_add_constraint(NsCons* c, const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    size_t n = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;

    if (nc_is_head(e, SYM_Element) || nc_is_head(e, SYM_NotElement)) {
        if (n != 2 || a[1]->type != EXPR_SYMBOL) return false;
        bool neg = nc_is_head(e, SYM_NotElement);
        const char* d = a[1]->data.symbol.name;
        if (d != SYM_Reals && d != SYM_Integers && d != SYM_Complexes) return false;
        if (d == SYM_Complexes && neg) return false;
        Expr* const* el = &a[0];
        size_t nel = 1;
        if (nc_is_head(a[0], SYM_List)) { el = a[0]->data.function.args; nel = a[0]->data.function.arg_count; }
        for (size_t i = 0; i < nel; i++)
            if (!nc_only_vars(el[i], c)) return false;
        if (d == SYM_Complexes) return true;            /* every number is one */
        for (size_t i = 0; i < nel; i++) {
            if (!neg && el[i]->type == EXPR_SYMBOL) {
                int k = cons_var_index(c, el[i]->data.symbol.name);
                if (k >= 0) c->var_real[k] = 1;         /* snapped and checked */
                if (d == SYM_Reals) continue;
            }
            NcKind k = d == SYM_Reals ? (neg ? NK_NOTREAL : NK_REAL)
                                      : (neg ? NK_NOTINT  : NK_INT);
            nc_add_atom(c, k, el[i], NULL);
        }
        return true;
    }

    for (size_t i = 0; i < n; i++)
        if (nc_is_head(e, SYM_Inequality) ? (i % 2 == 0 && !nc_only_vars(a[i], c))
                                          : !nc_only_vars(a[i], c))
            return false;

    if (nc_is_head(e, SYM_Inequality)) {
        /* Inequality[a, op1, b, op2, c, ...]. */
        if (n < 3 || n % 2 == 0) return false;
        for (size_t i = 1; i < n; i += 2) {
            int k = nc_rel_kind(a[i]);
            if (k < 0) return false;
        }
        for (size_t i = 1; i < n; i += 2)
            nc_add_atom(c, (NcKind)nc_rel_kind(a[i]), a[i - 1], a[i + 1]);
        return true;
    }
    int k = nc_rel_kind(hd);
    if (k < 0 || n < 2) return false;
    if (k == NK_NE) {
        /* Unequal[a, b, c, ...]: pairwise distinct. */
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++)
                nc_add_atom(c, NK_NE, a[i], a[j]);
        return true;
    }
    /* A chain a < b <= c ...: consecutive pairs. */
    for (size_t i = 0; i + 1 < n; i++)
        nc_add_atom(c, (NcKind)k, a[i], a[i + 1]);
    return true;
}

void nsolve_cons_free(NsCons* c) {
    if (!c) return;
    for (size_t i = 0; i < c->n; i++) {
        if (c->atoms[i].a) expr_free(c->atoms[i].a);
        if (c->atoms[i].b) expr_free(c->atoms[i].b);
        prog_free(c->atoms[i].pa);
        prog_free(c->atoms[i].pb);
    }
    free(c->atoms);
    free(c->names);
    free(c->var_real);
    free(c);
}

NsCons* nsolve_cons_compile(Expr* const* cons, size_t ncons, const Expr* varlist,
                            bool want_machine, long bits) {
    if (!nc_is_head(varlist, SYM_List)) return NULL;
    NsCons* c = calloc(1, sizeof(NsCons));
    c->nvar = varlist->data.function.arg_count;
    c->names = malloc(sizeof(const char*) * (c->nvar ? c->nvar : 1));
    c->var_real = calloc(c->nvar ? c->nvar : 1, 1);
    for (size_t i = 0; i < c->nvar; i++) {
        const Expr* v = varlist->data.function.args[i];
        if (v->type != EXPR_SYMBOL) { nsolve_cons_free(c); return NULL; }
        c->names[i] = v->data.symbol.name;
    }
    c->want_machine = want_machine;
    c->bits = want_machine ? 53 : bits;
    c->tol = pow(2.0, -0.5 * (double)c->bits);
    for (size_t i = 0; i < ncons; i++)
        if (!nc_add_constraint(c, cons[i])) { nsolve_cons_free(c); return NULL; }
    return c;
}

/* ------------------------------------------------------------------ *
 *  Deciding a solution
 * ------------------------------------------------------------------ */

/* The decision of one atom from its side values A, B and the difference
 * D = A - B (formed at the working precision); for a domain atom D is
 * A - Round[Re[A]].  The tolerance rule is the header's. */
static int nc_decide(NcKind k, NcCx A, NcCx B, NcCx D, double tol, double S) {
    double ma = hypot(A.re, A.im), mb = hypot(B.re, B.im);
    double sc = ma > mb ? ma : mb;
    if (S > sc) sc = S;
    double t = tol * sc;
    bool real_a = fabs(A.im) <= tol * (ma > S ? ma : S);
    switch (k) {
        case NK_LT: case NK_LE: case NK_GT: case NK_GE:
            if (!real_a || fabs(B.im) > tol * (mb > S ? mb : S)) return 0;
            if (k == NK_LT) return D.re < -t;
            if (k == NK_LE) return D.re <= t;
            if (k == NK_GT) return D.re > t;
            return D.re >= -t;
        case NK_EQ:      return hypot(D.re, D.im) <= t;
        case NK_NE:      return hypot(D.re, D.im) > t;
        case NK_REAL:    return real_a;
        case NK_NOTREAL: return !real_a;
        case NK_INT:     return real_a && fabs(D.re) <= t;
        case NK_NOTINT:  return !(real_a && fabs(D.re) <= t);
    }
    return -1;
}

/* side /. sol, numericalised at the working precision.  Owned. */
static Expr* nc_side_value(const NsCons* c, Expr* side, const Expr* sol) {
    Expr* sub = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                    (Expr*[]){ expr_copy(side), expr_copy((Expr*)sol) }, 2));
    Expr* num = eval_and_free(numericalize(sub, nc_spec(c)));
    expr_free(sub);
    return num;
}

/* A non-number a constraint side evaluated to at a numeric point: an
 * undefined value (a pole, 0/0) means the point is not in the set; anything
 * else (an unknown function) is undecidable. */
static int nc_nonnumber(const Expr* v) {
    if (nc_is_sym(v, SYM_ComplexInfinity) || nc_is_sym(v, SYM_Indeterminate)
        || nc_is_head(v, SYM_DirectedInfinity))
        return 0;
    return -1;
}

static int nc_atom_slow(const NsCons* c, const NcAtom* at, const Expr* sol, double S) {
    Expr* A = nc_side_value(c, at->a, sol);
    NcCx a, b = { 0.0, 0.0 }, d;
    if (!nc_to_cx(A, &a)) { int r = nc_nonnumber(A); expr_free(A); return r; }
    Expr* D;
    if (at->b) {
        Expr* B = nc_side_value(c, at->b, sol);
        if (!nc_to_cx(B, &b)) { int r = nc_nonnumber(B); expr_free(A); expr_free(B); return r; }
        D = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ expr_copy(A), expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), B }, 2) }, 2));
    } else if (at->kind == NK_INT || at->kind == NK_NOTINT) {
        Expr* re = expr_new_function(expr_new_symbol(SYM_Re), (Expr*[]){ expr_copy(A) }, 1);
        Expr* rd = expr_new_function(expr_new_symbol(SYM_Round), (Expr*[]){ expr_copy(re) }, 1);
        D = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ re, expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), rd }, 2) }, 2));
    } else {
        D = expr_new_integer(0);
    }
    expr_free(A);
    bool ok = nc_to_cx(D, &d);
    expr_free(D);
    if (!ok) return -1;
    return nc_decide(at->kind, a, b, d, c->tol, S);
}

#define NC_STACK_VARS 16

/* The magnitude scale of one solution: the largest |value| of any numeric
 * binding in it.  A computed solution carries an error relative to its own
 * size, not to 1 (a coordinate that should be 0 comes out at rounding level
 * times the others), so this -- not an absolute floor, which would call
 * x == 10^-10 "zero", and not the scale of the whole solution set, which would
 * do the same to the root 10^-3 beside a root 10^6 -- is what a near-zero
 * difference is measured against. */
static double nc_solution_scale(const Expr* sol) {
    double S = 0.0;
    if (!nc_is_head(sol, SYM_List)) return 0.0;
    for (size_t i = 0; i < sol->data.function.arg_count; i++) {
        const Expr* r = sol->data.function.args[i];
        NcCx v;
        if (nc_is_head(r, SYM_Rule) && r->data.function.arg_count == 2
            && nc_to_cx(r->data.function.args[1], &v)) {
            double m = hypot(v.re, v.im);
            if (m > S && isfinite(m)) S = m;
        }
    }
    return S;
}

int nsolve_cons_check(const NsCons* c, const Expr* sol, double S) {
    if (!nc_is_head(sol, SYM_List)) return -1;
    if (S < 0.0) S = nc_solution_scale(sol);
    NcCx vbuf[NC_STACK_VARS];
    unsigned char hbuf[NC_STACK_VARS];
    NcCx* vals = c->nvar <= NC_STACK_VARS ? vbuf : malloc(sizeof(NcCx) * c->nvar);
    unsigned char* have = c->nvar <= NC_STACK_VARS ? hbuf : malloc(c->nvar);
    memset(have, 0, c->nvar ? c->nvar : 1);
    for (size_t i = 0; i < sol->data.function.arg_count; i++) {
        const Expr* r = sol->data.function.args[i];
        if (!nc_is_head(r, SYM_Rule) || r->data.function.arg_count != 2) continue;
        const Expr* lhs = r->data.function.args[0];
        if (lhs->type != EXPR_SYMBOL) continue;
        int k = cons_var_index(c, lhs->data.symbol.name);
        if (k >= 0 && nc_to_cx(r->data.function.args[1], &vals[k])) have[k] = 1;
    }

    int result = 1;
    for (size_t i = 0; i < c->nvar && result != 0; i++) {
        if (!c->var_real[i]) continue;
        if (!have[i]) { result = -1; continue; }
        double m = hypot(vals[i].re, vals[i].im);
        if (fabs(vals[i].im) > c->tol * (m > S ? m : S)) result = 0;
    }
    for (size_t i = 0; i < c->n && result != 0; i++) {
        const NcAtom* at = &c->atoms[i];
        int r = -2;
        if (at->pa && (at->b == NULL ? (at->kind == NK_REAL || at->kind == NK_NOTREAL
                                        || at->kind == NK_INT || at->kind == NK_NOTINT)
                                     : at->pb != NULL)) {
            NcCx A, B = { 0.0, 0.0 }, D = { 0.0, 0.0 };
            bool missing = false;
            bool ok = prog_eval(at->pa, vals, have, &A, &missing);
            if (ok && at->b) ok = prog_eval(at->pb, vals, have, &B, &missing);
            if (missing) r = -1;
            else if (ok) {
                if (at->b) { D.re = A.re - B.re; D.im = A.im - B.im; }
                else       { D.re = A.re - floor(A.re + 0.5); }
                r = nc_decide(at->kind, A, B, D, c->tol, S);
            }
            /* else: non-finite in doubles -- decide through the evaluator */
        }
        if (r == -2) {
            /* An evaluator probe: a pole at this point (1/x at x = 0) is the
             * constraint failing, not a message for the user -- or for an
             * enclosing Check[]. */
            unsigned long fired = mth_msg_fired_count();
            mth_msg_suppress_push();
            r = nc_atom_slow(c, at, sol, S);
            mth_msg_suppress_pop();
            mth_msg_fired_restore(fired);
        }
        if (r == 0) result = 0;
        else if (r < 0) result = -1;
    }
    if (vals != vbuf) free(vals);
    if (have != hbuf) free(have);
    return result;
}

/* A copy of `sol` with each variable the constraints show real given as its
 * real part.  `sol` borrowed; returns owned. */
static Expr* nc_snap_real(const NsCons* c, const Expr* sol) {
    bool need = false;
    for (size_t i = 0; i < sol->data.function.arg_count && !need; i++) {
        const Expr* r = sol->data.function.args[i];
        if (nc_is_head(r, SYM_Rule) && r->data.function.arg_count == 2
            && r->data.function.args[0]->type == EXPR_SYMBOL
            && nc_is_head(r->data.function.args[1], SYM_Complex)) {
            int k = cons_var_index(c, r->data.function.args[0]->data.symbol.name);
            if (k >= 0 && c->var_real[k]) need = true;
        }
    }
    if (!need) return expr_copy((Expr*)sol);
    size_t n = sol->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        const Expr* r = sol->data.function.args[i];
        int k = -1;
        if (nc_is_head(r, SYM_Rule) && r->data.function.arg_count == 2
            && r->data.function.args[0]->type == EXPR_SYMBOL
            && nc_is_head(r->data.function.args[1], SYM_Complex)
            && r->data.function.args[1]->data.function.arg_count == 2)
            k = cons_var_index(c, r->data.function.args[0]->data.symbol.name);
        if (k >= 0 && c->var_real[k])
            a[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_copy(r->data.function.args[0]),
                                  expr_copy(r->data.function.args[1]->data.function.args[0]) }, 2);
        else
            a[i] = expr_copy((Expr*)r);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), a, n);
    free(a);
    return out;
}

Expr* nsolve_cons_filter(const NsCons* c, Expr* lst, bool strict, bool* undecidable) {
    if (undecidable) *undecidable = false;
    if (!nc_is_head(lst, SYM_List)) return lst;
    size_t n = lst->data.function.arg_count;
    Expr** keep = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nk = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* sol = lst->data.function.args[i];
        int r = nsolve_cons_check(c, sol, -1.0);
        if (r < 0 && strict) {
            for (size_t j = 0; j < nk; j++) expr_free(keep[j]);
            free(keep);
            expr_free(lst);
            if (undecidable) *undecidable = true;
            return NULL;
        }
        if (r == 0) continue;
        keep[nk++] = (r > 0) ? nc_snap_real(c, sol) : expr_copy((Expr*)sol);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), keep, nk);
    free(keep);
    expr_free(lst);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Inequalities as residuals, for the real branch-and-prune search
 * ------------------------------------------------------------------ */

/* g = b - a, evaluated (an owned Expr) */
static Expr* nc_diff(const Expr* b, const Expr* a) {
    Expr* na = expr_new_function(expr_new_symbol(SYM_Times),
                   (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)a) }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                             (Expr*[]){ expr_copy((Expr*)b), na }, 2));
}

static void nc_push_ineq(Expr*** g, bool** s, size_t* n, size_t* cap, Expr* e, bool strict) {
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 8;
        *g = realloc(*g, *cap * sizeof(Expr*));
        *s = realloc(*s, *cap * sizeof(bool));
    }
    (*g)[*n] = e; (*s)[*n] = strict; (*n)++;
}

/* one relation a op b as g op' 0 with g >= 0 (or > 0) */
static void nc_rel_ineq(Expr*** g, bool** s, size_t* n, size_t* cap,
                        int kind, const Expr* a, const Expr* b) {
    if (kind == NK_LT || kind == NK_LE) nc_push_ineq(g, s, n, cap, nc_diff(b, a), kind == NK_LT);
    else                                nc_push_ineq(g, s, n, cap, nc_diff(a, b), kind == NK_GT);
}

bool nsolve_cons_inequalities(Expr* const* cons, size_t ncons,
                              Expr*** g_out, bool** strict_out, size_t* n_out) {
    Expr** g = NULL; bool* s = NULL; size_t n = 0, cap = 0;
    bool ok = true;
    for (size_t c = 0; c < ncons && ok; c++) {
        const Expr* e = cons[c];
        if (e->type != EXPR_FUNCTION) { ok = false; break; }
        size_t na = e->data.function.arg_count;
        Expr* const* a = e->data.function.args;
        if (nc_is_head(e, SYM_Unequal)) continue;                 /* decided on the roots */
        if (nc_is_head(e, SYM_Element)) {
            if (na == 2 && nc_is_sym(a[1], SYM_Reals)) continue;  /* the search is real */
            ok = false; break;
        }
        if (nc_is_head(e, SYM_Inequality)) {
            if (na < 3 || na % 2 == 0) { ok = false; break; }
            for (size_t i = 1; i < na && ok; i += 2) {
                int k = nc_rel_kind(a[i]);
                if (k != NK_LT && k != NK_LE && k != NK_GT && k != NK_GE) {
                    if (k == NK_NE) continue;
                    ok = false; break;
                }
                nc_rel_ineq(&g, &s, &n, &cap, k, a[i - 1], a[i + 1]);
            }
            continue;
        }
        int k = nc_rel_kind(e->data.function.head);
        if ((k == NK_LT || k == NK_LE || k == NK_GT || k == NK_GE) && na >= 2) {
            for (size_t i = 0; i + 1 < na; i++) nc_rel_ineq(&g, &s, &n, &cap, k, a[i], a[i + 1]);
            continue;
        }
        ok = false;
    }
    if (!ok) {
        for (size_t i = 0; i < n; i++) expr_free(g[i]);
        free(g); free(s);
        *g_out = NULL; *strict_out = NULL; *n_out = 0;
        return false;
    }
    *g_out = g; *strict_out = s; *n_out = n;
    return true;
}
