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

/* Exact term ratio f(k+1)/f(k) of a hypergeometric term (sum_converge.c), or
 * NULL when f is not recognised as one. */
Expr* sum_term_ratio(Expr* f, Expr* k);

/* Registration of SumConvergence (sum_convergence.c). */
void sum_convergence_init(void);

#endif
