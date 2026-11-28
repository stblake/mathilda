/* risch_logkernel.h — exact logarithm kernels for ansatz matching.
 *
 * The ansatz engines (Cherry's dilogarithm, polylogarithm and li engines over
 * a log or exponential tower) match a candidate answer by turning every
 * logarithm into an independent symbol and requiring the residual
 * D[ansatz] - f to vanish as a polynomial identity in those symbols.  That
 * identity proves D[ansatz] = f only if every rewrite that produced the
 * symbols is an identity of analytic functions.  The real-line rewrites the
 * engines used to make are not: Log[theta] -> c x, the PowerExpand splits
 * Log[x^2] -> 2 Log[x] and Log[a/b] -> Log[a] - Log[b] hold on the real line
 * (or the positive axis) and are off by 2 Pi I k elsewhere, and once such a
 * branch constant is multiplied by a non-constant factor (x Log[...],
 * Log[...] Log[...]) the "answer" has the right derivative only on a strip.
 *
 * Here each distinct logarithm is its own kernel: Log[z] is keyed by the
 * canonical rational function Factor[Together[z]] of the tower variable, and
 * only a positive rational content is split off (Log[k g] = Log[k] + Log[g]
 * for k > 0 is exact for every g).  Distinct keys are treated as independent
 * symbols, so a matched identity holds for every value of the kernels and in
 * particular for their true values: it is an identity of analytic functions.
 * Logarithms that differ by a branch constant (Log[x^2] and 2 Log[x], Log[-x]
 * and Log[x]) simply do not cancel; the ansatz then needs the kernel the
 * answer really carries.  Treating dependent kernels as independent can only
 * lose a solution, never certify a wrong one.
 */

#ifndef MATHILDA_RISCH_LOGKERNEL_H
#define MATHILDA_RISCH_LOGKERNEL_H

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

#define RT_LOGKER_MAX 64

typedef struct {
    Expr*  g[RT_LOGKER_MAX];   /* canonical log argument (owned)            */
    Expr*  s[RT_LOGKER_MAX];   /* its kernel symbol <prefix>k<i>  (owned)   */
    size_t n;
    char   prefix[16];         /* symbol prefix, e.g. "chdl$"               */
} RtLogKer;

/* An empty table whose kernel symbols are named <prefix>k0, <prefix>k1, ... */
void rt_logker_init(RtLogKer* K, const char* prefix);
void rt_logker_free(RtLogKer* K);

/* e (adopted) with every Log[z] whose argument depends on v replaced by its
 * exact kernel form Log[k] + kernel(g), g = Factor[Together[z]] / k, k the
 * positive rational content (absent when 1).  When bar is non-NULL a g that
 * depends on bar is left as Log[g] (the exponential tower keeps x outside the
 * theta kernels; the caller rejects such a residual Log), as is any Log once
 * the table is full.  Logs free of v are left alone.  Returns the evaluated
 * owned result, or NULL. */
Expr* rt_logker_normalize(Expr* e, Expr* v, Expr* bar, RtLogKer* K);

/* The canonical kernel form of Log[z] for a single argument z (borrowed):
 * same as rt_logker_normalize on Log[z].  Owned, unevaluated-safe. */
Expr* rt_logker_log(Expr* z, Expr* v, Expr* bar, RtLogKer* K);

/* The coefficients of the polynomial p (adopted) in vars (adopted, a List) as
 * a List, or NULL when p is not a polynomial in vars.  Sparse
 * (CoefficientRules), so a residual in many kernel symbols costs its number of
 * monomials, not the dense CoefficientList tensor.  Quiet, with the
 * fired-message count restored (an internal probe invisible to Check). */
Expr* rt_logker_coefficients(Expr* p, Expr* vars);

/* The List {extra..., kernels of K that occur in e}: the variables of a
 * residual's polynomial identity.  extra (n_extra entries) is copied. */
Expr* rt_logker_varlist(const RtLogKer* K, Expr* e, Expr** extra, size_t n_extra);

/* One level of a leveled ansatz: the candidates i (answer term basis[i] =
 * syms[i] * term, its kernel-normalised derivative dbasis[i]) with
 * lev[i] <= maxlev.  Solves Fk == Sum dbasis_i for the syms as a polynomial
 * identity in {vars, the kernels of K that occur} (quiet Solve), assembles the
 * answer with free unknowns pinned to 0, and accepts it only through
 * rt_answer_verified_analytic(Q, f, x).  Borrows everything; returns the
 * verified owned answer or NULL. */
Expr* rt_logker_solve_level(Expr* f, Expr* x, Expr* Fk,
                            Expr** basis, Expr** dbasis, Expr** syms,
                            const int* lev, size_t nc, int maxlev,
                            const RtLogKer* K, Expr** vars, size_t nvars);

#endif /* MATHILDA_RISCH_LOGKERNEL_H */
