/*
 * sum_conv.h -- the symbolic convergence engine behind SumConvergence and the
 * Sum / NSum convergence gate.
 *
 * A term t(k) of a series is read on the asymptotic scale
 *
 *     t(k) ~ C exp( sum_e c_e k^e + F k Log[k] )  G^k  k^A  Log[k]^B  Log[Log[k]]^E
 *
 * with C != 0 and every coefficient an EXACT expression that may contain
 * parameters (SumScale).  The levels, in decreasing order of growth, are
 * k^e (e > 1), k Log[k] (F), k (G), k^e (0 < e < 1), Log[k] (A), Log[Log[k]]
 * (B) and Log[Log[Log[k]]] (E).  The convergence condition is generated from
 * the record level by level (sum_conv_cond.c, derivation there): the first
 * level whose real part is off its threshold decides; a unimodular base
 * G != 1 makes the series converge iff the remaining amplitude tends to 0
 * (Dirichlet), and an imaginary coefficient at a logarithmic level does the
 * same one level down (Euler-Maclaurin + the Dirichlet integral test).
 *
 * The engine is three-valued: a condition (True, False or a Boolean
 * combination of relations in the parameters) or NULL, "cannot decide".
 * NULL never means divergent.
 */
#ifndef MATHILDA_SUM_CONV_H
#define MATHILDA_SUM_CONV_H

#include "expr.h"
#include <stdbool.h>

#define SUM_SCALE_MAXPW 6

typedef struct {
    int   npw;                        /* exp(c k^e) levels, e != 1         */
    Expr* pe[SUM_SCALE_MAXPW];        /* e (exact positive rational)       */
    Expr* pc[SUM_SCALE_MAXPW];        /* c                                 */
    Expr* F;                          /* coefficient of k Log[k]           */
    Expr* G;                          /* geometric base G^k                */
    Expr* A;                          /* power of k                        */
    Expr* B;                          /* power of Log[k]                   */
    Expr* E;                          /* power of Log[Log[k]]              */
    bool  rough;    /* a factor that is asymptotic but not smooth
                       (Prime[k]): comparison only, no Dirichlet step      */
    bool  zero;     /* the term is identically 0                           */
} SumScale;

void sum_scale_init(SumScale* s);
void sum_scale_clear(SumScale* s);

/* Read the evaluated term f at the symbolic index k into *s (initialised by
 * the caller).  False when f has another shape.  When a leading coefficient
 * in the parameters is not provably nonzero, *split (when non-NULL and still
 * NULL) receives an owned copy of it: the caller decides the case split. */
bool sum_scale_read(Expr* f, Expr* k, Expr* as, SumScale* s, Expr** split);

/* The record of a hypergeometric term, from its exact term ratio (Gauss's
 * test generalised): r = t(k+1)/t(k) = G k^F (1 + a/k + ...) gives
 * t ~ C (k!)^F G^k k^(a - F), stored on the exp(F k Log k) convention.
 * Same split protocol. */
bool sum_scale_hypergeometric(Expr* f, Expr* k, Expr* as, SumScale* s, Expr** split);

/* Parameter values at which a hypergeometric term terminates -- a numerator
 * factor Pochhammer[c, k + d] with c an integer <= 0, Binomial[c, k + d]
 * with c an integer >= 0 -- (owned Or, or NULL); and those at which a content
 * factor of the term ratio vanishes (x == 0 in n! x^n), sum_scale_zero_set.
 * Both are convergent cases the record (generic parameters) cannot see. */
Expr* sum_scale_termination(Expr* f, Expr* k);
Expr* sum_scale_zero_set(Expr* f, Expr* k);

/* cond || (the zero-set disjuncts that cond does not already imply);
 * consumes cond. */
Expr* sum_conv_add_zero_set(Expr* cond, Expr* f, Expr* k);

/* The condition for Sum[t, {k, ., Infinity}] to converge, from the record
 * (owned; NULL when undecidable).  Unsimplified but evaluated. */
Expr* sum_scale_condition(const SumScale* s, Expr* as);

/* The full engine: the condition for Sum[f, {k, ., Infinity}] (f evaluated at
 * the shadowed index k) under the assumptions `as` (may be NULL), already
 * canonicalised; NULL when undecided.  Internal probes are silent. */
Expr* sum_conv_condition(Expr* f, Expr* k, Expr* as);

/* Canonical form of a convergence condition (consumes c): Abs[x] <= r && x != 1
 * shapes, Re[p] > 1 orientation, and the assumptions applied (Refine; Reduce
 * over the reals for parameters known to be real). */
Expr* sum_conv_canonical(Expr* c, Expr* as);

/* The eventual sign of a real g as k -> Infinity: +1, -1, or 0 (undecided);
 * a g tending to 0 is signed through k^m g (sum_conv_cond.c). */
int sum_conv_eventual_sign(Expr* g, Expr* k);

/* f has a smooth scale record (no rough factor) whose modulus provably tends
 * to 0: for a one-signed f that makes it eventually decreasing in modulus, as
 * a function of real k too (Hardy field). */
bool sum_conv_smooth_decreasing(Expr* f, Expr* k, Expr* as);

/* The decay (|f| -> 0) and absolute-convergence conditions of f's scale
 * record (owned, reduced under as); false when f has no record. */
bool sum_conv_record_conditions(Expr* f, Expr* k, Expr* as, Expr** decay, Expr** absn,
                                bool* rough);

/* Dirichlet / Dedekind: the region where f = (oscillation with bounded
 * partial sums) x (amplitude of bounded variation tending to 0); NULL when f
 * has no such split. */
Expr* sum_conv_dirichlet_region(Expr* f, Expr* k, Expr* as);

/* Euler-Maclaurin: where Integral |f'| < oo, Sum f and Integral f converge
 * together.  *where (owned) gets that region; the result (owned) is the
 * integral's convergence condition, or NULL when undecided or f is not a
 * smooth function of real k (sum_conv_methods.c). */
Expr* sum_conv_euler_maclaurin(Expr* f, Expr* k, Expr* as, Expr** where);

/* Van der Corput tier (sum_conv_osc.c): A(k) Osc(phi(k)) with a smooth
 * non-linear phase.  for_method = false: the condition when it holds for
 * every parameter value (exact for 0 < e < 1), else NULL.  for_method = true:
 * List[conv, div] for the sufficient theorems (owned), or the exact
 * condition, or NULL. */
Expr* sum_conv_vdc(Expr* f, Expr* k, Expr* as, bool for_method);

/* Diophantine tier: n^-p |T(q n)|^-k by the irrationality measure of Pi;
 * True / False where decided for every parameter value, else NULL. */
Expr* sum_conv_diophantine(Expr* f, Expr* k, Expr* as);

/* Named convergence tests (sum_conv_methods.c).  Semantics, shared by all:
 * a test decides where it is conclusive, the parameter region where it is
 * inconclusive is completed by the full engine, and the result is NULL
 * (unevaluated) where the test does not apply or is conclusive nowhere. */
typedef enum {
    SCM_AUTO, SCM_RATIO, SCM_ROOT, SCM_RAABE, SCM_INTEGRAL,
    SCM_GAUSS, SCM_BERTRAND, SCM_KUMMER, SCM_CONDENSATION, SCM_ERMAKOFF,
    SCM_DIRICHLET, SCM_ABEL, SCM_EULERMACLAURIN, SCM_VANDERCORPUT
} SumConvMethodKind;

typedef struct {
    SumConvMethodKind kind;
    const Expr* seq;      /* "Sequence" -> b (borrowed; NULL: the default) */
    int depth;            /* "Depth" -> k (BertrandTest), default 1        */
} SumConvMethod;

/* Method -> name | {name, opt -> v, ...}: false on an unknown name or a
 * suboption the test does not take (the input then stays unevaluated). */
bool sum_conv_method_parse(const Expr* opt, SumConvMethod* m);

/* The condition by the named test (owned) or NULL. */
Expr* sum_conv_method_test(const SumConvMethod* m, Expr* f, Expr* n, Expr* as);

/* Exact term ratio f(k+1)/f(k) of a hypergeometric term (sum_converge.c), or
 * NULL when f is not recognised as one. */
Expr* sum_term_ratio(Expr* f, Expr* k);

/* Registration of SumConvergence (sum_convergence.c). */
void sum_convergence_init(void);

#endif
