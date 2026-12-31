/* integrate_risch_transcendental.h — recursive transcendental Risch integrator.
 *
 * `Integrate`RischTranscendental[f, x]` is the recursive Risch decision
 * procedure for transcendental elementary functions (the Bronstein/Roach
 * lineage): a recursive integrator organised around a differential
 * transcendental tower over a single integration variable, with dedicated
 * rational, logarithmic, exponential, and (flag-gated) special-function
 * cases.
 *
 * Arithmetic is grounded in Mathilda's existing Expr/poly/rat machinery
 * (Together, Apart, Factor, PolynomialGCD, RowReduce, D) — each kernel is
 * aliased to a fresh polynomial variable and manipulated with those
 * primitives; there is no separate polynomial-list representation.  The
 * rational base case delegates to `Integrate`BronsteinRational`.
 *
 * It is reachable via the explicit backtick form and via
 * `Integrate[f, x, Method -> "RischTranscendental"]`, and it is a stage in the
 * Integrate Automatic cascade.  As a
 * decision procedure, every branch is correct by construction: each case
 * fires only behind an exact structural certificate that already proves
 * the closed form it emits, so the result is NOT checked by
 * differentiation (Risch integration is not a guess-and-verify search).
 *
 * (The parallel-Risch RischNorman / RischNormanBlake heuristics it once ran
 * beside were removed in v0.163; ParallelMixedTower subsumes both.)
 *
 * Memory contract follows the standard Mathilda BuiltinFunc rule: the
 * caller (evaluator) owns `res`; on success the builtin returns a
 * freshly-allocated Expr*, on failure NULL (the call bubbles symbolic).
 */

#ifndef MATHILDA_INTEGRATE_RISCH_TRANSCENDENTAL_H
#define MATHILDA_INTEGRATE_RISCH_TRANSCENDENTAL_H

#include <stdbool.h>
#include "expr.h"

/* Bronstein RdeBoundDegree leading-degree bound for the Risch differential equation
 * D[q] + f q = p in a single monomial v.  Returns an upper bound on deg_v(q).
 *   dpv          deg_v(p)  (as deg(numerator) - deg(denominator))
 *   dfv          deg_v(f)  (likewise)
 *   deriv_lowers true for a deriv-lowering monomial (base x under d/dx, or a logarithmic
 *                kernel); false for a deriv-preserving one (an exponential kernel).
 *   m_res        the Bronstein resonance integer for the leading-coefficient
 *                cancellation sub-case (nonnegative), or -1 when none applies; the bound
 *                is widened monotonically to max(naive, m_res) in the cancellation config.
 * See the definition in integrate_risch_transcendental.c for the full derivation and a proof
 * that both cancellation configurations are pre-empted (so m_res == -1) on every
 * reachable call.  Exposed so the degree arithmetic — including the resonance widening —
 * can be unit-tested directly without constructing an integrand. */
long rt_rde_var_bound(long dpv, long dfv, bool deriv_lowers, long m_res);

/* Public package entry for `Integrate`RischTranscendental[f, x]`.
 * Returns a freshly-allocated antiderivative Expr* on success, or NULL
 * on failure (the call bubbles back as unevaluated). */
Expr* builtin_rischtranscendental(Expr* res);

/* Enable/disable the constant-base debasing pre-pass (a^u -> E^(u Log a)).
 * Returns the PREVIOUS setting so callers can save/restore.  The Integrate
 * inexact path disables it around the rationalised cascade: a float base
 * (2.71828^x) is rationalised to a large exact fraction upstream, and debasing
 * that fraction would manufacture a spuriously "exact" Log-based closed form
 * that then numericalises to a degraded exponent — inexact inputs must instead
 * observe the conservative inexact-in / inexact-out contract. */
bool rt_transcendental_set_debase(bool enabled);

/* Register the Integrate`RischTranscendental package symbol in the global
 * symbol table.  Called from integrate_init() during core_init().
 * Idempotent. */
void integrate_risch_transcendental_init(void);

/* The answer check of the Risch stage: PossibleZeroQ[D[r, x] - f], or of its
 * PowerExpand (principal-branch convention only).  Borrows r, f, x. */
bool rt_answer_verified(Expr* r, Expr* f, Expr* x);

/* The analytic half of rt_answer_verified: D[r, x] - f is zero as a function
 * over C (the exact exponential normal form, or PossibleZeroQ, which samples x
 * off the real line), with no PowerExpand pass.  The ansatz engines that match
 * in exact log kernels (Cherry's dilogarithm, polylogarithm and li engines,
 * risch_logkernel.h) accept an answer only through this, so an answer they
 * return is an antiderivative everywhere, not only on the positive axis.
 * Borrows r, f, x. */
bool rt_answer_verified_analytic(Expr* r, Expr* f, Expr* x);

/* True while Risch`ElementaryIntegralQ's rt_decide is running the integrator:
 * only the existence of a verified elementary antiderivative matters there,
 * not its printed form, so cosmetic post-passes (the trig front end's real
 * reconstruction, an unbounded Simplify) are skipped. */
bool rt_decision_only(void);

/* The whole transcendental integrator on f (owned result, NULL: declined). */
Expr* rt_integrate(Expr* f, Expr* x);

#endif /* MATHILDA_INTEGRATE_RISCH_TRANSCENDENTAL_H */
