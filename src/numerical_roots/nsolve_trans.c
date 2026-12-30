/*
 * nsolve_trans.c -- non-real solutions of a square elementary-function system
 * for NSolve over the complexes (issue #318).  See nsolve_trans.h and
 * docs/design/nsolve_transcendental_systems.md.
 *
 * Cost.  One ComplexExpand of the system; per starting point one machine
 * FindRoot (a few Newton steps on the evaluator); per accepted root one
 * Krawczyk search on a box of relative width 1e-6 in 2n real dimensions,
 * which certifies in a handful of interval evaluations.  The number of
 * starting points is fixed (SEEDS_BASE + SEEDS_PER_VAR n) and the loop stops
 * as soon as `want` roots are in hand.
 */
#include "nsolve_trans.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "core.h"          /* tc_deadline_passed */
#include "eval.h"
#include "expr.h"
#include "memacct.h"       /* MTH_CF_POLL_DUE */
#include "message.h"       /* mth_msg_suppress_push/pop, fired count */
#include "numeric.h"       /* numericalize, numeric_bits_to_digits */
#include "sym_names.h"
#include "findroot.h"      /* builtin_findroot */
#include "nsolve_bnp.h"    /* the Krawczyk search, on a small box */
#ifdef USE_MPFR
#include <mpfr.h>
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define SEEDS_BASE     24     /* starting points: SEEDS_BASE + SEEDS_PER_VAR n */
#define SEEDS_PER_VAR  24
#define NEWTON_ITERS   60     /* FindRoot MaxIterations for a starting point   */
#define CERT_REL       1e-6   /* certification box half-width, relative        */
#define SAME_REL       1e-6   /* two roots are one within this relative distance */
#define REAL_REL       1e-7   /* |Im| below this (relative): a real candidate   */
#define RESID_REL      1e-10  /* residual fallback, relative to the term scale  */

static bool is_head(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

static Expr* fn1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}
static Expr* fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

/* A numeric Expr as a complex double; false for anything symbolic. */
static bool cdbl(const Expr* e, double* re, double* im) {
    *im = 0.0;
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: *re = (double)e->data.integer; return true;
        case EXPR_REAL:    *re = e->data.real;            return true;
        case EXPR_BIGINT:  *re = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *re = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        case EXPR_FUNCTION:
            if (is_head(e, SYM_Complex) && e->data.function.arg_count == 2) {
                double a, b, t;
                if (cdbl(e->data.function.args[0], &a, &t) && cdbl(e->data.function.args[1], &b, &t)) {
                    *re = a; *im = b; return true;
                }
                return false;
            }
            if (is_head(e, SYM_Rational) && e->data.function.arg_count == 2) {
                double a, b, t;
                if (cdbl(e->data.function.args[0], &a, &t) && cdbl(e->data.function.args[1], &b, &t) && b != 0.0) {
                    *re = a / b; return true;
                }
            }
            return false;
        default: return false;
    }
}

/* True when `e` holds a non-real number (I, Complex[..]): F(conj z) is then
 * not conj F(z), and roots do not come in conjugate pairs. */
static bool has_complex(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (is_head(e, SYM_Complex)) return true;
    if (has_complex(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_complex(e->data.function.args[i])) return true;
    return false;
}

/* ---- the realified system ---- */

typedef struct {
    size_t n, m;          /* complex variables, complex equations             */
    Expr** rvars;         /* 2n: a_0..a_{n-1}, b_0..b_{n-1}                    */
    Expr** rres;          /* 2m: Re f_0..Re f_{m-1}, Im f_0..Im f_{m-1}       */
    bool certifiable;     /* false once the tape declined the realification   */
} Real;

static Expr* priv_symbol(const char* stem, size_t j) {
    char name[64];
    snprintf(name, sizeof name, "NSolve`Private`%s%zu", stem, j);
    return expr_new_symbol(name);
}

static void real_build(Real* R, Expr* const* res, size_t m, Expr* const* vars, size_t n) {
    R->n = n; R->m = m; R->certifiable = true;
    R->rvars = malloc(2 * n * sizeof(Expr*));
    Expr** rules = malloc(n * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) {
        R->rvars[j] = priv_symbol("re", j);
        R->rvars[n + j] = priv_symbol("im", j);
        Expr* z = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
            expr_copy(R->rvars[j]),
            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                expr_new_symbol(SYM_I), expr_copy(R->rvars[n + j]) }, 2) }, 2);
        rules[j] = fn2(SYM_Rule, expr_copy(vars[j]), z);
    }
    Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, n);
    free(rules);
    Expr** rr = malloc(2 * m * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) {
        Expr* sub = eval_and_free(fn2(SYM_ReplaceAll, expr_copy(res[i]), expr_copy(rl)));
        rr[i] = eval_and_free(fn1(SYM_ComplexExpand, fn1(SYM_Re, expr_copy(sub))));
        rr[m + i] = eval_and_free(fn1(SYM_ComplexExpand, fn1(SYM_Im, sub)));
        /* a leftover Re / Im / Arg (an expansion ComplexExpand could not
         * finish) is caught by the tape, which does not read them */
    }
    expr_free(rl);
    R->rres = rr;
}

static void real_free(Real* R) {
    for (size_t j = 0; j < 2 * R->n; j++) expr_free(R->rvars[j]);
    free(R->rvars);
    for (size_t i = 0; i < 2 * R->m; i++) expr_free(R->rres[i]);
    free(R->rres);
}

/* Krawczyk on a box about z (re/im pairs).  1: exactly one root there, its
 * polished value in out; 0: no root (or not a unique one) -- the candidate is
 * refuted; -1: the realification is outside the tape (use the residual test);
 * -2: a time / memory limit. */
static int certify(Real* R, const double* z, double* out) {
    if (!R->certifiable) return -1;
    size_t n = R->n;
    double* box = malloc(4 * n * sizeof(double));
    for (size_t j = 0; j < n; j++) {
        double re = z[2 * j], im = z[2 * j + 1];
        double r = CERT_REL * (1.0 + hypot(re, im));
        box[2 * j] = re - r;           box[2 * j + 1] = re + r;
        box[2 * (n + j)] = im - r;     box[2 * (n + j) + 1] = im + r;
    }
    BnpOpts bo = { NULL, NULL, 0, -1, box, 0 };
    Expr* sols = NULL;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    BnpStatus st = nsolve_bnp_reals(R->rres, 2 * R->m, R->rvars, 2 * n, &bo, &sols, NULL, NULL);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    free(box);
    int rc;
    if (st == BNP_DECLINE) {
        R->certifiable = false;       /* the same tape declines every box */
        rc = -1;
    } else if (st == BNP_TIMEOUT) {
        rc = -2;
    } else if (st == BNP_OK && sols && sols->data.function.arg_count == 1) {
        Expr* s = sols->data.function.args[0];
        rc = 1;
        for (size_t j = 0; j < n && rc == 1; j++) {
            double a, b, t;
            if (!cdbl(s->data.function.args[j]->data.function.args[1], &a, &t)
                || !cdbl(s->data.function.args[n + j]->data.function.args[1], &b, &t)) rc = 0;
            else { out[2 * j] = a; out[2 * j + 1] = b; }
        }
    } else {
        rc = 0;
    }
    if (sols) expr_free(sols);
    return rc;
}

/* The residual test: every |f_i(z)| <= RESID_REL max(1, scale_i), scale_i
 * the value at z of f_i with every Plus / Times operand in absolute value. */
static Expr* term_magnitude(const Expr* e) {
    if (is_head(e, SYM_Plus) || is_head(e, SYM_Times)) {
        size_t k = e->data.function.arg_count;
        Expr** a = malloc((k ? k : 1) * sizeof(Expr*));
        for (size_t i = 0; i < k; i++) a[i] = term_magnitude(e->data.function.args[i]);
        Expr* r = expr_new_function(expr_copy(e->data.function.head), a, k);
        free(a);
        return r;
    }
    return fn1(SYM_Abs, expr_copy((Expr*)e));
}

static Expr* point_rules(Expr* const* vars, size_t n, const double* z) {
    Expr** r = malloc(n * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) {
        Expr* v = z[2 * j + 1] == 0.0 ? expr_new_real(z[2 * j])
            : fn2(SYM_Complex, expr_new_real(z[2 * j]), expr_new_real(z[2 * j + 1]));
        r[j] = fn2(SYM_Rule, expr_copy(vars[j]), v);
    }
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), r, n);
    free(r);
    return l;
}

static double value_at(const Expr* f, const Expr* rules) {
    Expr* sub = eval_and_free(fn2(SYM_ReplaceAll, expr_copy((Expr*)f), expr_copy((Expr*)rules)));
    Expr* num = eval_and_free(numericalize(sub, numeric_machine_spec()));
    expr_free(sub);
    double re, im;
    double v = cdbl(num, &re, &im) ? hypot(re, im) : INFINITY;
    expr_free(num);
    return v;
}

static bool residual_ok(Expr* const* res, size_t m, Expr* const* vars, size_t n, const double* z) {
    Expr* rules = point_rules(vars, n, z);
    bool ok = true;
    for (size_t i = 0; i < m && ok; i++) {
        double v = value_at(res[i], rules);
        if (!(v <= RESID_REL)) {
            Expr* tm = term_magnitude(res[i]);
            double s = value_at(tm, rules);
            expr_free(tm);
            ok = isfinite(v) && isfinite(s) && v <= RESID_REL * fmax(1.0, s);
        }
    }
    expr_free(rules);
    return ok;
}

/* ---- Newton ---- */

/* FindRoot[{eqs}, {{x, x0}, ...}, opt], in the scalar form FindRoot[eq,
 * {x, x0}, opt] for one equation (whose complex start the system form does
 * not take).  Every argument is consumed. */
static Expr* findroot_call(Expr** eqs, Expr** st, size_t n, Expr* opt) {
    Expr* a0 = n == 1 ? eqs[0] : expr_new_function(expr_new_symbol(SYM_List), eqs, n);
    Expr* a1 = n == 1 ? st[0] : expr_new_function(expr_new_symbol(SYM_List), st, n);
    return expr_new_function(expr_new_symbol(SYM_FindRoot), (Expr*[]){ a0, a1, opt }, 3);
}

/* FindRoot from the start z (re/im pairs); the converged point in out.  At
 * `digits` > 0 the run is at that WorkingPrecision.  Its diagnostics are a
 * probe's: neither printed nor seen by Check. */
static bool newton(Expr* const* res, size_t m, Expr* const* vars, size_t n,
                   const double* z, double* out, long digits) {
    Expr** eqs = malloc(m * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) eqs[i] = fn2(SYM_Equal, expr_copy(res[i]), expr_new_integer(0));
    Expr** st = malloc(n * sizeof(Expr*));
    for (size_t j = 0; j < n; j++) {
        Expr* v = fn2(SYM_Complex, expr_new_real(z[2 * j]), expr_new_real(z[2 * j + 1]));
        st[j] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(vars[j]), v }, 2);
    }
    Expr* opt = digits > 0
        ? fn2(SYM_Rule, expr_new_symbol(SYM_WorkingPrecision), expr_new_integer(digits))
        : fn2(SYM_Rule, expr_new_symbol(SYM_MaxIterations), expr_new_integer(NEWTON_ITERS));
    Expr* call = findroot_call(eqs, st, n, opt);
    free(eqs); free(st);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* fr = builtin_findroot(call);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    expr_free(call);
    if (!fr) return false;
    bool ok = is_head(fr, SYM_List) && fr->data.function.arg_count == n;
    for (size_t j = 0; j < n && ok; j++) {
        Expr* r = NULL;
        for (size_t k = 0; k < fr->data.function.arg_count && !r; k++) {
            Expr* q = fr->data.function.args[k];
            if (is_head(q, SYM_Rule) && q->data.function.arg_count == 2
                && expr_eq(q->data.function.args[0], vars[j])) r = q->data.function.args[1];
        }
        ok = r && cdbl(r, &out[2 * j], &out[2 * j + 1])
             && isfinite(out[2 * j]) && isfinite(out[2 * j + 1]);
    }
    expr_free(fr);
    return ok;
}

/* ---- the root set ---- */

typedef struct { double* z; size_t cnt, cap, n; } Set;

static double vnorm(const double* z, size_t n) {
    double s = 0.0;
    for (size_t j = 0; j < n; j++) s = hypot(s, hypot(z[2 * j], z[2 * j + 1]));
    return s;
}

static bool set_has(const Set* S, const double* z) {
    for (size_t k = 0; k < S->cnt; k++) {
        const double* w = S->z + 2 * k * S->n;
        bool same = true;
        for (size_t j = 0; j < S->n && same; j++) {
            double d = hypot(z[2 * j] - w[2 * j], z[2 * j + 1] - w[2 * j + 1]);
            same = d <= SAME_REL * (1.0 + hypot(w[2 * j], w[2 * j + 1]));
        }
        if (same) return true;
    }
    return false;
}

static void set_add(Set* S, const double* z) {
    if (S->cnt == S->cap) {
        S->cap = S->cap ? 2 * S->cap : 8;
        S->z = realloc(S->z, S->cap * 2 * S->n * sizeof(double));
    }
    memcpy(S->z + 2 * S->cnt * S->n, z, 2 * S->n * sizeof(double));
    S->cnt++;
}

static bool is_real_point(const double* z, size_t n) {
    for (size_t j = 0; j < n; j++)
        if (fabs(z[2 * j + 1]) > REAL_REL * (1.0 + fabs(z[2 * j]))) return false;
    return true;
}

static size_t g_sort_n;
static int cmp_root(const void* pa, const void* pb) {
    const double* a = pa; const double* b = pb;
    double na = vnorm(a, g_sort_n), nb = vnorm(b, g_sort_n);
    if (na != nb) return na < nb ? -1 : 1;
    for (size_t j = 0; j < 2 * g_sort_n; j++)
        if (a[j] != b[j]) return a[j] < b[j] ? -1 : 1;
    return 0;
}

/* Accept a converged candidate: certified (or residual-tested), new,
 * non-real.  Returns -2 on a time / memory stop, else the number added. */
static int consider(Set* S, Real* R, Expr* const* res, size_t m, Expr* const* vars,
                    size_t n, const double* z, bool conj_sym) {
    if (is_real_point(z, n) || set_has(S, z)) return 0;
    double* w = malloc(2 * n * sizeof(double));
    int c = certify(R, z, w);
    int added = 0;
    if (c == -2) { free(w); return -2; }
    if (c == -1) {
        if (residual_ok(res, m, vars, n, z)) { memcpy(w, z, 2 * n * sizeof(double)); c = 1; }
    }
    if (c == 1 && !is_real_point(w, n) && !set_has(S, w)) {
        set_add(S, w);
        added++;
        if (conj_sym) {
            for (size_t j = 0; j < n; j++) w[2 * j + 1] = -w[2 * j + 1];
            if (!set_has(S, w)) { set_add(S, w); added++; }
        }
    }
    free(w);
    return added;
}

static uint64_t lcg(uint64_t* s) {
    *s = *s * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
    return *s >> 11;
}
static double unif(uint64_t* s) { return (double)lcg(s) / 9007199254740992.0; }

Expr* nsolve_trans_complex(Expr* const* res, size_t m, Expr* const* vars, size_t n,
                           const Expr* extra, long want, unsigned long seed,
                           bool want_machine, long bits) {
    if (want <= 0 || m != n || n == 0)
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    bool conj_sym = true;
    for (size_t i = 0; i < m && conj_sym; i++) if (has_complex(res[i])) conj_sym = false;

    Real R;
    real_build(&R, res, m, vars, n);
    /* collect a full sample before choosing the `want` smallest, so that
     * MaxRoots -> 3 keeps the nearest roots, not the first ones met */
    long target = want < 16 ? 16 : want;
    Set S = { NULL, 0, 0, n };
    double* z = malloc(2 * n * sizeof(double));
    double* w = malloc(2 * n * sizeof(double));
    bool stop = false;

    /* the caller's candidates (Solve's roots on principal branches) */
    if (extra && is_head(extra, SYM_List)) {
        for (size_t k = 0; k < extra->data.function.arg_count && !stop && (long)S.cnt < target; k++) {
            Expr* sol = extra->data.function.args[k];
            if (!is_head(sol, SYM_List) || sol->data.function.arg_count != n) continue;
            bool ok = true;
            for (size_t j = 0; j < n && ok; j++) {
                Expr* r = sol->data.function.args[j];
                ok = is_head(r, SYM_Rule) && r->data.function.arg_count == 2
                     && expr_eq(r->data.function.args[0], vars[j])
                     && cdbl(r->data.function.args[1], &z[2 * j], &z[2 * j + 1]);
            }
            if (!ok) continue;
            int a = consider(&S, &R, res, m, vars, n, z, conj_sym);
            if (a == -2) stop = true;
        }
    }

    /* starting points of slowly growing modulus; with conjugate symmetry the
     * first coordinate stays in the upper half plane */
    uint64_t st = (uint64_t)seed * UINT64_C(0x9E3779B97F4A7C15) + UINT64_C(0x2545F4914F6CDD1D);
    size_t nseed = SEEDS_BASE + SEEDS_PER_VAR * n;
    for (size_t s = 0; s < nseed && !stop && (long)S.cnt < target; s++) {
        if (tc_deadline_passed() || MTH_CF_POLL_DUE()) { stop = true; break; }
        double rho = 0.5 + 0.75 * (double)s / (double)n;
        for (size_t j = 0; j < n; j++) {
            double r = rho * (0.5 + unif(&st));
            double th = (j == 0 && conj_sym) ? M_PI * (0.05 + 0.9 * unif(&st))
                                             : 2.0 * M_PI * unif(&st);
            z[2 * j] = r * cos(th);
            z[2 * j + 1] = r * sin(th);
        }
        if (!newton(res, m, vars, n, z, w, 0)) continue;
        if (consider(&S, &R, res, m, vars, n, w, conj_sym) == -2) stop = true;
    }
    free(z);
    real_free(&R);

    if (stop && (tc_deadline_passed() || MTH_CF_POLL_DUE())) {
        free(w); free(S.z);
        return NULL;
    }

    g_sort_n = n;
    if (S.cnt > 1) qsort(S.z, S.cnt, 2 * n * sizeof(double), cmp_root);
    size_t keep = S.cnt;
    if ((long)keep > want) keep = (size_t)want;
    Expr** sols = malloc((keep ? keep : 1) * sizeof(Expr*));
    size_t ns = 0;
    long digits = want_machine ? 0 : (long)numeric_bits_to_digits(bits);
    for (size_t k = 0; k < keep; k++) {
        const double* p = S.z + 2 * k * n;
        Expr* sol = NULL;
        if (digits > 0) {
            /* polish the certified root at the requested precision */
            Expr** eqs = malloc(m * sizeof(Expr*));
            for (size_t i = 0; i < m; i++) eqs[i] = fn2(SYM_Equal, expr_copy(res[i]), expr_new_integer(0));
            Expr** sp = malloc(n * sizeof(Expr*));
            for (size_t j = 0; j < n; j++)
                sp[j] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(vars[j]),
                            fn2(SYM_Complex, expr_new_real(p[2 * j]), expr_new_real(p[2 * j + 1])) }, 2);
            Expr* call = findroot_call(eqs, sp, n,
                fn2(SYM_Rule, expr_new_symbol(SYM_WorkingPrecision), expr_new_integer(digits)));
            free(eqs); free(sp);
            unsigned long fired = mth_msg_fired_count();
            mth_msg_suppress_push();
            Expr* fr = eval_and_free(call);
            mth_msg_suppress_pop();
            mth_msg_fired_restore(fired);
            if (is_head(fr, SYM_List) && fr->data.function.arg_count == n) {
                Expr** rr = malloc(n * sizeof(Expr*));
                size_t got = 0;
                for (size_t j = 0; j < n; j++) {
                    for (size_t q = 0; q < n; q++) {
                        Expr* r = fr->data.function.args[q];
                        if (is_head(r, SYM_Rule) && r->data.function.arg_count == 2
                            && expr_eq(r->data.function.args[0], vars[j])) { rr[got++] = expr_copy(r); break; }
                    }
                    if (got != j + 1) break;
                }
                if (got == n) sol = expr_new_function(expr_new_symbol(SYM_List), rr, n);
                else for (size_t j = 0; j < got; j++) expr_free(rr[j]);
                free(rr);
            }
            expr_free(fr);
        }
        if (!sol) sol = point_rules(vars, n, p);
        sols[ns++] = sol;
    }
    free(w); free(S.z);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), sols, ns);
    free(sols);
    return eval_and_free(out);
}
