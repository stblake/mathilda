#ifndef SUM_H
#define SUM_H

#include <stdint.h>
#include "expr.h"

/*
 * Sum[f, {i, imax}]                evaluate sum_{i=1}^{imax} f
 * Sum[f, {i, imin, imax}]          sum_{i=imin}^{imax} f
 * Sum[f, {i, imin, imax, di}]      step di
 * Sum[f, {i, {i1, i2, ...}}]       successive values
 * Sum[f, {i,...}, {j,...}, ...]    multiple (nested) sums
 * Sum[f, i]                        indefinite sum (antidifference)
 *
 * Implemented as a dispatcher (this file) that handles iteration and a
 * Method cascade over the context-qualified sub-algorithms
 * Sum`Polynomial, Sum`Geometric, Sum`Gosper, ... -- mirroring how Integrate
 * dispatches to Integrate`BronsteinRational etc.
 */
Expr* builtin_sum(Expr* res);

/*
 * Convergence of an infinite series / product (sum_converge.c).  f is the
 * evaluated term at the symbolic index k (the caller shadows k); only the
 * tail k -> Infinity is examined.  UNKNOWN never means "diverges".
 */
typedef enum {
    SUM_CONV_UNKNOWN = 0,
    SUM_CONV_YES,           /* the series converges                  */
    SUM_CONV_NO             /* it diverges (Sum::div)                */
} SumConvergence;

typedef enum {
    PROD_CONV_UNKNOWN = 0,
    PROD_CONV_YES,          /* converges to a nonzero limit          */
    PROD_CONV_DIV,          /* tends to Infinity or has no limit     */
    PROD_CONV_ZERO          /* tends to 0 (the product IS 0)         */
} ProductConvergence;

SumConvergence sum_series_convergence(Expr* f, Expr* k);
ProductConvergence product_convergence(Expr* f, Expr* k);

/*
 * The asymptotic growth |t_k| ~ C geo^k k^ad Log[k]^lg of an evaluated term,
 * as the growth test reads it (products and real powers of polynomials, of
 * logarithms of such factors, c^(a k + b), a bounded Sin / Cos of a linear
 * argument, and sums with one strictly dominant term).  False when the term
 * has another shape.
 */
typedef struct {
    double ad, lg;      /* algebraic and logarithmic orders        */
    double geo;         /* |c| of a geometric factor c^k (1: none) */
    bool alt;           /* a (-1)^k factor                          */
    bool osc;           /* a bounded non-decaying oscillation       */
} SumGrowth;

bool sum_term_growth(Expr* f, Expr* k, SumGrowth* g);

/* t = c (a k + b)^e with c, a, b, e free of k and exactly one factor of t in
 * k (sum_hurwitz.c)?  The parts are owned by the caller on success; t is not
 * consumed.  The shape of the Hurwitz zeta series, shared by Sum`Hurwitz and
 * NSum's Hurwitz closed form. */
bool sum_power_of_linear(Expr* t, Expr* k, Expr** c, Expr** a, Expr** b, Expr** e);

/*
 * Signs of period 2 in a term.  sum_has_period2_sign: f contains c^(a k + b)
 * with c^a == -1 ((-1)^k, (-1)^(k + 1), I^(2 k)) -- when `nonfactor_only`,
 * only an occurrence under a head other than Times / Plus counts (inside a
 * Log, a power, ...: not a sign the term is merely multiplied by).
 * sum_drop_unit_geometric: a fresh copy of e with every c^(a k + b) whose c^a
 * is exactly 1 replaced by c^b, its value at the integers ((-1)^(2 m + 1) ->
 * -1), evaluated.
 */
bool  sum_has_period2_sign(Expr* f, Expr* k, bool nonfactor_only);
Expr* sum_drop_unit_geometric(Expr* e, Expr* k);

/*
 * The term test of an infinite product, from the factor's growth alone:
 * PROD_CONV_DIV when |f| does not tend to 1 -- *grows = true when |f| tends
 * to a limit above 1 or to Infinity (the partial products blow up), false
 * when |f| -> 1 but f itself keeps alternating in sign (no limit) --,
 * PROD_CONV_ZERO when |f| tends to a limit below 1, PROD_CONV_UNKNOWN when f
 * may tend to 1 or the growth is not readable.  product_convergence applies
 * it too.
 */
ProductConvergence product_term_test(Expr* f, Expr* k, bool* grows);

/*
 * Convergence of Sum[f, {k, ., Infinity}] decided from the growth alone, in
 * the form a COMPARISON argument may use: YES only for absolute convergence,
 * NO when the terms do not tend to 0 or f is eventually of one sign and its
 * series diverges.  A Plus is decided term by term (all YES -> YES, one NO
 * among YES -> NO).  For a caller that compares a summand it cannot read
 * directly (f(Prime[k]), an arithmetic function times a smooth weight) with
 * this smooth model: conditional convergence (Leibniz, Dirichlet) needs a
 * monotonicity that does not transfer through the comparison.
 */
SumConvergence sum_comparison_convergence(Expr* f, Expr* k);

/*
 * The direction of the partial sums of a divergent Sum[f, {k, ., Infinity}]:
 * +1 when Re of them tends to +Infinity, -1 to -Infinity, 0 when it cannot be
 * shown (an alternating, oscillating or geometric term, a complex leading
 * coefficient with Re 0, a Limit that does not close).  Read from the growth:
 * f ~ C k^ad Log[k]^lg, C = Limit[f/(k^ad Log[k]^lg)], direction sign(Re C);
 * a Plus by its one divergent term.  For NProduct, whose log-sum diverging to
 * -Infinity is a product tending to 0.  The caller has shown divergence; this
 * only reads its sign.
 */
int sum_divergence_direction(Expr* f, Expr* k);

/*
 * Periodic coefficients (sum_periodic.c).  A term whose index k enters
 * through periodic atoms -- Mod[P(k), q], JacobiSymbol[P(k), q],
 * DirichletCharacter[q, j, P(k)], and c^(a k + b), Sin/Cos/Tan/...[a k + b]
 * of rational frequency -- is decomposed by residue class modulo the least
 * common period m of its atoms (proved, then checked on three periods).  The
 * decomposition is applied when an atom is opaque to the growth tests (Mod,
 * JacobiSymbol, DirichletCharacter) or sits inside a head other than Times /
 * Plus; a plain sign or trigonometric factor is left to the routes that read
 * it.
 *
 * sum_periodic_residues: the m terms f_r(j) = f at k = n0 + d (m j + r) with
 * every atom replaced by its value at k = n0 + d r (owned array of owned
 * Exprs, *m_out = m), or NULL when f has no such atom or m > 256.
 * sum_periodic_term_test: +1 when f_r(j) -> 0 as j -> Infinity is proved, -1
 * when disproved, 0 undecided.
 * sum_periodic_convergence: NO when a class does not tend to 0, else the
 * verdict on the atom-free total H(j) = Sum_r f_r(j); called by
 * sum_series_convergence.
 * sum_periodic_group: H(j) when every class provably tends to 0 (so that
 * Sum_i f(n0 + d i) = Sum_{j >= 0} H(j) whenever either converges), NULL
 * otherwise.
 */
Expr** sum_periodic_residues(Expr* f, Expr* k, Expr* n0, Expr* d, Expr* j, int64_t* m_out);
int    sum_periodic_term_test(Expr* fr, Expr* j);
SumConvergence sum_periodic_convergence(Expr* f, Expr* k);
Expr*  sum_periodic_group(Expr* f, Expr* k, Expr* n0, Expr* d, Expr* j, int64_t* m_out);
/* The Hurwitz closed form of Sum_{i >= 0} f(n0 + d i) when every term of every
 * class is a power c (a j + b)^(-s) of a linear form, unsimplified, with its
 * conditions proved (NULL otherwise): Sum c a^(-s) Zeta[s, b/a] per order,
 * the regularised digamma sum at s = 1. */
Expr*  sum_periodic_hurwitz(Expr* f, Expr* k, Expr* n0, Expr* d);

void sum_init(void);

#endif
