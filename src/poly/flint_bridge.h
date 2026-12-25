/*
 * flint_bridge.h
 * --------------
 * Boundary between Mathilda's Expr trees and FLINT's polynomial types, for the
 * fast/rigorous algebraic-extension arithmetic engine described in
 * ALGEBRAIC_EXTENSION_ARITHMETIC_PLAN.md.
 *
 * The whole module is a no-op when Mathilda is built without FLINT
 * (USE_FLINT undefined): the entry points still exist and link, but
 * flint_bridge_available() returns 0 and the conversion/operation routines
 * return NULL, so callers fall back to the classical (slower but rigorous)
 * path. This mirrors the USE_MPFR / USE_LAPACK / USE_GRAPHICS graceful-degrade
 * policy.
 *
 * M1 scope (this file): the rational multivariate case R = Q[x_1..x_n] only,
 * exercised end-to-end through a scaffolding builtin so the bridge can be
 * verified before any real consumer (Cancel/Together/Factor) is re-pointed.
 * Number fields (gr/ANTIC) and the parametric Q(t)(alpha) outer loop arrive in
 * M2/M3.
 */
#ifndef FLINT_BRIDGE_H
#define FLINT_BRIDGE_H

#include "expr.h"

#ifdef __cplusplus
extern "C" {
#endif

/* 1 if this build links FLINT (>= 3.0), 0 otherwise. */
int flint_bridge_available(void);

/*
 * Multivariate GCD over Q.
 *
 * Recognises `a` and `b` as elements of Q[x_1..x_n] (variables = the free
 * symbols occurring in them; coefficients integer or Rational), computes their
 * GCD with FLINT's fmpq_mpoly_gcd, and renders the (FLINT-monic) result back to
 * a fresh Expr the caller owns.
 *
 * Returns NULL — leaving the caller to use the classical path — when FLINT is
 * absent, when either input is not a polynomial over Q in recognisable
 * variables (e.g. contains an inexact real, a negative/symbolic power, or an
 * unrecognised head), or on any internal failure. Never mutates its arguments.
 */
Expr* flint_multivariate_gcd(const Expr* a, const Expr* b);

/*
 * As flint_multivariate_gcd, but rescales the result to the primitive-integer,
 * positive-leading associate that Mathilda's classical PolynomialGCD path
 * returns (Gauss's lemma: content(gcd) = gcd(content a, content b)). This makes
 * it a transparent drop-in for the two-argument PolynomialGCD that Cancel /
 * Together / Simplify issue, with identical output but far greater speed on
 * multivariate polynomials over Q. Same NULL-fallback contract as above.
 */
Expr* flint_multivariate_gcd_normalized(const Expr* a, const Expr* b);

/* Exact division a / b over Q[x_1..x_n]: the quotient when b divides a exactly,
 * else NULL (inexact, or out of scope — parametric / algebraic coefficients).
 * Fast and overflow-free (fmpq_mpoly_divides); bypasses the classical
 * pseudo-division that is quadratic-plus on dense, large-coefficient inputs. */
Expr* flint_multivariate_divexact(const Expr* a, const Expr* b);
/* Quotient (mode 1), remainder (2) or both (0) in x of polynomials over Q whose
 * divisor has a rational leading coefficient in x; NULL otherwise. */
Expr* flint_multivariate_divrem_monic_lead(const Expr* a, const Expr* b, const Expr* x, int mode);

/*
 * Fully expand a polynomial over Q[x_1..x_n] to its distributed normal form
 * (Plus of Times[coeff, x_i^e_i, ...] monomials), via fmpq_mpoly.  This is the
 * accelerator behind `Expand`: converting the tree to fmpq_mpoly does the
 * multiplication and collection in packed FLINT arithmetic — orders of
 * magnitude faster than the generic Expr schoolbook multiply on dense,
 * high-degree inputs (e.g. (1 + x + 5 x^3 + 8 x^17)^341).
 *
 * Returns a fresh Expr the caller owns, or NULL — leaving the caller on the
 * classical path — when FLINT is absent, when `e` is purely numeric (nothing to
 * expand), or when `e` is not a polynomial over Q in recognisable variables (an
 * inexact real, a negative/fractional/symbolic power, or a transcendental head
 * such as Sin/Log).  Never mutates its argument.  The caller is responsible for
 * bounding the result size beforehand; this routine will build whatever the
 * input demands. */
Expr* flint_expand_polynomial(const Expr* e);

/* Expand a polynomial in the tower generators whose coefficients live in one
 * number field Q(theta) — coefficients that are rationals, AlgebraicNumber[theta,
 * {..}] (all sharing one theta), or, for the Gaussian field Q(i), Complex[a,b].
 * Does the expansion natively (substitute theta -> a fresh variable, expand in
 * packed fmpq_mpoly, reduce modulo theta's minimal polynomial) and returns the
 * result with AlgebraicNumber/rational coefficients — the same value the generic
 * Expand produces, without routing every partial product through the evaluator.
 * Returns NULL (caller falls back to the generic distributor) when `e` is not a
 * polynomial over a single such field, or without FLINT. */
Expr* flint_expand_polynomial_field(const Expr* e);
/* Expand a polynomial whose generators include opaque kernels (f[1],
 * g[x[i], x[j]], Sin[x], ...) over Q, each maximal kernel a variable.  NULL
 * when the input holds no kernel, a kernel with its own multiplication
 * semantics (System non-NumericFunction heads, UpValues), anything outside
 * Plus/Times/Power(n >= 0)/rationals/symbols, or more than 128 generators.
 * The result is an unevaluated tree; the caller evaluates it. */
Expr* flint_expand_polynomial_kernels(const Expr* e);

/* The numerators c_0 .. c_(N-1) of the truncated inverse of a series whose
 * coefficients a[0..na) are polynomials over Q in symbols and opaque kernels
 * (the grammar of flint_expand_polynomial_kernels): with a0 = a[0] != 0,
 *     c_0 = 1,   c_k = -sum_{i=1..k} a_i a0^(i-1) c_(k-i),
 * so 1/a = sum_k c_k a0^-(k+1) t^k.  The whole recurrence runs on FLINT
 * multivariate polynomials, each coefficient converted once in and once out
 * (c_out[k] owned, an unevaluated sum of monomials).  Returns 1 on success, 0
 * to decline (outside the grammar, a0 == 0, too many generators, or a passed
 * TimeConstrained deadline); c_out is then untouched. */
int flint_series_inv_numerators(Expr* const* a, size_t na, size_t N, Expr** c_out);

/* Native field-coefficient CoefficientRules read-off.  For `poly` a polynomial
 * in the user variables vars[0..nvars) with coefficients in one number field
 * Q(theta) (rationals, AlgebraicNumber[theta,{..}] all sharing one theta, or,
 * for Q(i), bare Complex), returns for each distinct gens-monomial its exponent
 * vector (in user-variable order) and its coefficient, the coefficient in the
 * SAME canonical form flint_expand_polynomial_field produces.
 *
 * On success returns the monomial count (>= 0) and hands the caller two malloc'd
 * arrays it owns: *exps_out is count*nvars ints (row-major, user order; free()),
 * *coeffs_out is count owned Expr* (expr_free each, then free the array).
 * Returns -1 to decline (not a single-field polynomial in `vars`, a stray free
 * symbol, a non-symbol variable, an all-scalar/tau-free field, or without
 * FLINT); the caller then uses the generic path.  Never mutates `poly`. */
int flint_field_monomials(const Expr* poly, Expr* const* vars, int nvars,
                          int64_t** exps_out, Expr*** coeffs_out, size_t* count_out);

/* Plain-Q counterpart of flint_field_monomials: `poly` a polynomial in EXACTLY
 * `vars` with rational coefficients (no other symbol, no denominator, no
 * negative power).  Converts to fmpq_mpoly (to_mpoly multiplies an unexpanded
 * product natively) and reads the (exponent vector, rational coefficient) terms
 * straight out, skipping the generic Expr Expand + per-term walk + Orderless
 * re-sort.  Same output contract and return convention as flint_field_monomials
 * (count >= 0 on success, -1 to decline; caller uses the generic path).
 * MATHILDA_NO_POLYQ_MONOMIALS forces a decline (A/B). */
int flint_polynomial_monomials(const Expr* poly, Expr* const* vars, int nvars,
                               int64_t** exps_out, Expr*** coeffs_out, size_t* count_out);

/* True (1) when `e` is a polynomial over Q in recognisable variables — i.e. the
 * kind of expression flint_expand_polynomial accepts (built from integers,
 * rationals, symbols, Plus/Times, and non-negative integer Power). Numeric
 * constants qualify. Lets a caller partition a product into the factors FLINT
 * can multiply and the rest. Always 0 without FLINT. */
int flint_is_polynomial_over_q(const Expr* e);

/*
 * Decide whether `e` is the zero polynomial in its opaque generators — the SAME
 * generator set poly.c's is_zero_poly / collect_variables use: bare symbols AND
 * maximal non-polynomial kernels (Log[x], Sin[x], x^x, …), each treated as an
 * independent indeterminate. This is the FLINT-backed accelerator for
 * is_zero_poly: it converts `e` (with every generator mapped to an fmpq_mpoly
 * variable) to packed FLINT arithmetic and calls fmpq_mpoly_is_zero, turning the
 * classical per-level Expr-expand / CoefficientList recursion — exponential on
 * multi-generator inputs — into one linear-ish conversion.
 *
 * Returns:
 *    1  -> provably the zero polynomial,
 *    0  -> provably non-zero,
 *   -1  -> declined (FLINT absent, or a generator/coefficient FLINT can't model
 *          — an inexact real, an irrational/symbolic constant such as Pi used as
 *          a coefficient, a Complex coefficient, a non-integer/symbolic exponent,
 *          or FLINT-internal overflow). The caller falls back to the classical
 *          is_zero_poly_depth, which decides the same verdict.
 *
 * Deterministic and pure (no randomness), matching the classical predicate's
 * contract. Never mutates `e`. Always returns -1 without FLINT.
 */
int flint_mpoly_is_zero(const Expr* e);

/*
 * Native base-field Risch differential-equation solver for the exponential
 * tower, over Q(xvar): solves  Dq + f q = g  (D = d/d(xvar)) for the solution
 * y, where f is a polynomial (f = i·u' for e^u, u a polynomial in xvar, so
 * WeakNormalizer is trivial) and g is a rational function over Q(xvar). Runs
 * RdeNormalDenominator + RdeBoundDegreeBase + Bronstein's SPDE ladder +
 * PolyRischDENoCancel entirely in fmpq_poly — f and g are converted straight to
 * fmpq_poly, so NONE of the base-field arithmetic touches the generic evaluator
 * (this is where the seconds of Together/Cancel on a degree-2n denominator go).
 * Returns:
 *    1  solved — *y_out = the reduced rational solution y as an Expr,
 *    0  no solution of bounded degree exists (authoritative decline),
 *   -1  out of scope — g not univariate over Q, or f not a polynomial (the
 *       primitive/log tower, where weak normalization is non-trivial) — the
 *       caller falls back to the Expr RDE path.
 * Without FLINT this always returns -1.
 */
int flint_rde_base_solve_fg(const Expr* f, const Expr* g,
                            const char* xvar, Expr** y_out);

/*
 * Univariate GCD over a real quadratic number field Q(sqrt d) (M2, p=0, r=1).
 *
 * Recognises `a`, `b` as univariate polynomials in a single variable x whose
 * coefficients lie in Q(sqrt d) for one square-root generator `Sqrt[d]` (d a
 * positive non-square integer). Computes the GCD rigorously in the field —
 * using the relation d = (sqrt d)^2, so e.g. gcd(x^2 - 2, x - Sqrt[2]) is the
 * true x - Sqrt[2], a split the free-variable / rational view cannot see — via
 * FLINT's generic-ring number-field layer (gr_ctx_init_nf + gr_poly_gcd), and
 * renders the FLINT-monic result back to an Expr with coefficients p + q Sqrt[d].
 *
 * Returns NULL (caller falls back) when there is no radical (the pure-rational
 * case — use flint_multivariate_gcd), when more than one distinct radical or
 * more than one variable appears (towers / multivariate-over-a-field are later
 * milestones), or on any out-of-scope construct. Never mutates its arguments.
 */
Expr* flint_numberfield_gcd(const Expr* a, const Expr* b);

/*
 * Univariate GCD over a cyclotomic field Q(zeta_n) (M2, p=0, r=1).
 *
 * Recognises roots of unity `(-1)^(p/q) = Power[-1, Rational[p,q]]` in the
 * coefficients (one variable), works in Q(zeta_N) with N = 2*lcm(q) and minimal
 * polynomial Phi_N, and renders the monic GCD back with coefficients in powers
 * of the generator (-1)^(1/Q). Returns NULL when there is no root of unity, when
 * a radical also appears (a tower — later work), the imaginary unit `Complex[0,1]`
 * appears (deferred), or for any other out-of-scope construct.
 */
Expr* flint_cyclotomic_gcd(const Expr* a, const Expr* b);

/*
 * Univariate GCD over a tower of square-root extensions Q(√d_1,…,√d_r), r ≥ 2
 * (M2). The tower is collapsed to a single primitive element θ = Σ c_i √d_i by
 * rational linear algebra (each √d_i acts as a known matrix in the product
 * basis), the GCD is computed in the absolute field Q(θ), and the result is read
 * back into the product basis (single radicals Sqrt[∏ d_i]). Returns NULL when
 * fewer than two distinct radicals appear, when the radicals are not independent
 * (no primitive θ of full degree 2^r), or for any out-of-scope construct.
 */
Expr* flint_tower_gcd(const Expr* a, const Expr* b);

/*
 * Dispatch helpers for consumers (PolynomialGCD, Cancel, Together, …).
 *
 * flint_extension_gcd: tries Q(√d) → Q(ζ_n) → tower, returning NULL when no
 *   algebraic generator is present — so a caller keeps its classical path for
 *   plain Q[x] and parametric inputs, and only the under-reduced extension cases
 *   are taken over. This is the recommended consumer entry point.
 * flint_polynomial_gcd: the full chain, plain rational multivariate first.
 *
 * Both return NULL when FLINT is not compiled in. Neither mutates its arguments;
 * the returned Expr is owned by the caller.
 */
Expr* flint_extension_gcd(const Expr* a, const Expr* b);
Expr* flint_polynomial_gcd(const Expr* a, const Expr* b);

/*
 * flint_field_gcd: GCD over a number field K = Q(theta) in ANY number of
 * polynomial variables — the case every engine above declines, because they are
 * all built on gr_poly over an antic nf_t and that is K[x] only.  Multivariate
 * input therefore reached the classical pseudo-remainder PRS in poly.c, whose
 * content is INTEGER content: a coefficient in K contributes content 1, both
 * operands stay non-primitive over K, and the first pseudo-remainder
 * lc(B)*A - lc(A)*B vanishes identically whenever the two share a factor and
 * agree in degree — so the loop handed back the SECOND OPERAND, which is not a
 * common divisor (MATHILDA_DIVERGENCES A26).
 *
 * Both coefficient spellings are accepted: the canonical
 * AlgebraicNumber[theta, {..}] form, and raw radicals / Root objects (mapped
 * into one common field first and rendered back in the caller's own spelling).
 *
 * The algorithm is the classical modular (Encarnacion) one: reduce modulo a
 * prime, split M mod p into its distinct irreducible factors, run
 * fq_nmod_mpoly_gcd in each residue field, CRT the components back into
 * F_p[t]/(M), then CRT across primes and reconstruct the rationals.  Splitting
 * is not an optimisation but a necessity — for a non-cyclic Galois group such
 * as Q(sqrt2, sqrt3) no prime keeps M irreducible at all.
 *
 * Every result is CERTIFIED before it is returned: the candidate is monic, so
 * its leading monomial is tau-free while M's is tau^n, the two are coprime,
 * {G, M} is therefore a Groebner basis by Buchberger's first criterion, and
 * fmpq_mpoly_divrem_ideal decides "G divides the operand over K" exactly.  An
 * unlucky prime or a premature reconstruction costs an iteration, never a wrong
 * answer.  NULL on any decline (no algebraic content, incompatible generators,
 * a non-polynomial operand, or nothing certified within the prime budget), so
 * the caller keeps its existing path.  Set MATHILDA_NO_FIELD_GCD=1 to A/B it.
 *
 * A DECLINE IS THE FAILURE MODE TO WATCH.  It is not a slow answer: the caller's
 * post-check in poly_gcd_internal then returns 1, which is a valid common divisor
 * and so passes every downstream check while the real gcd is simply lost.  At
 * v0.230 that happened above ~831 bits of coefficient and for every degree-6
 * radical field, unnoticed because both answered.  tests/bench_field_gcd.c is the
 * standing guard: every case is built as d*u and d*v and must come back an
 * associate of d, with a decline counted as a failure.
 *
 * Costs, measured (MATHILDA_FIELD_GCD_STATS=1 prints the per-stage profile): the
 * residue-field gcds are essentially the whole of it, ~90% against everything
 * else combined, so the prime is chosen to minimise how far M splits -- one
 * multivariate gcd runs per irreducible factor.  Coefficients are linear-ish in
 * size (997 bits 7 ms, 13,288 bits 136 ms) and term count is sub-quadratic
 * (1.94x the terms for 2.33x the time).
 */
Expr* flint_field_gcd(const Expr* a, const Expr* b);
/* flint_field_gcd also for univariate inputs with independent atoms (for a
 * caller whose univariate engines have declined). */
Expr* flint_field_gcd_any(const Expr* a, const Expr* b);

/*
 * Plain multivariate polynomial operations over Q[x_1..x_n] (no algebraic
 * extension): the rational analogues of the extension helpers above, exposed
 * for the System` builtins (PolynomialGCD/Resultant/Factor) and the FLINT`
 * context wrappers. Each returns a fresh Expr the caller owns, or NULL when the
 * input is not a polynomial over Q in recognisable variables / out of scope /
 * FLINT absent, so the caller keeps its classical path.
 *
 *   flint_polynomial_resultant: Res_x(a, b) with `var` the elimination
 *     variable (a symbol); all other free symbols are coefficients.
 *   flint_polynomial_factor / _squarefree: irreducible / squarefree
 *     factorisation over Q, rendered as Times[const, base^exp, ...].
 *
 * (GCD is flint_multivariate_gcd / flint_polynomial_gcd above.) These emit
 * FLINT-canonical output (monic factors/GCD over Q); the System`-builtin
 * callers renormalise to Mathematica's primitive-over-Z convention.
 */
Expr* flint_polynomial_resultant(const Expr* a, const Expr* b, const Expr* var);
Expr* flint_polynomial_factor(const Expr* p);
Expr* flint_polynomial_factor_squarefree(const Expr* p);

/*
 * Univariate integer-polynomial factorisation via FLINT (fmpz_poly_factor).
 * Recognises `p` as a polynomial in exactly one variable (detected with FLINT's
 * own bignum-safe variable scan, so it is robust to large coefficients) whose
 * coefficients are all integers (EXPR_INTEGER or EXPR_BIGINT). Returns the
 * factorisation as an evaluated Times[content, factor^exp, ...] Expr the caller
 * owns, in Mathematica's convention: each irreducible factor is primitive with
 * positive leading coefficient (so 4x^2-9 -> (2x-3)(2x+3), NOT the monic
 * 4(x-3/2)(x+3/2) an fmpq factorisation would give) and the signed integer
 * content is emitted as a separate factor. Returns NULL when `p` is not a
 * univariate polynomial over Z (multivariate, rational/symbolic coefficient,
 * a denominator, degree < 1) or FLINT is absent, so the caller keeps its
 * classical path. This is the transparent fast path for Factor[] on univariate
 * integer polynomials — and it fixes a classical-pipeline bug where a bignum
 * coefficient is misclassified as a variable and its term dropped.
 */
Expr* flint_univariate_factor_auto(const Expr* p);

/*
 * Univariate GCD over a parametric radical field Q(t_1..t_p)(sqrt k) where the
 * radicand k is itself a free symbol (parameter), not an integer — the
 * `p >= 1, r = 1, deg = 2` regime, i.e. the Goursat blocker ring Q(a,b,k)(sqrt k).
 * Since sqrt(k) is transcendental over Q(t) with k = (sqrt k)^2, the field is
 * Q(t_1..t_p, sqrt k), so the GCD reduces to an ordinary multivariate GCD over Q
 * after substituting sqrt(k) -> S, k -> S^2 (fmpq_mpoly_gcd), then reading back.
 * Returns NULL when there is no symbolic radical, when a second radical / cube
 * root / root of unity also appears, or for any out-of-scope construct.
 */
Expr* flint_parametric_sqrt_gcd(const Expr* a, const Expr* b);

/*
 * Resultant Res_var(a, b) over a parametric radical field Q(t_1..t_p)(sqrt k),
 * k a free symbol. Via the same sqrt(k) -> S, k -> S^2 collapse used by the GCD,
 * so FLINT's fmpq_mpoly_resultant does the work. This is what makes the
 * Rothstein-Trager resultant Res_x(A - t D', D) over Q(a,b,k)(sqrt k) tractable
 * (the classical symbolic subresultant PRS blows up on the radical
 * coefficients). Returns NULL when there is no symbolic radical, when `var` is
 * the radicand, or for any out-of-scope construct.
 */
Expr* flint_parametric_sqrt_resultant(const Expr* a, const Expr* b,
                                      const Expr* var);

/*
 * Factor / squarefree-factor a polynomial over a parametric radical field
 * Q(t_1..t_p)(sqrt k), k a free symbol. Via the sqrt(k) -> S, k -> S^2 collapse
 * the field is the rational function field Q(t.., sqrt k), so factoring reduces
 * to ordinary multivariate factoring over Q (fmpq_mpoly_factor) — FLINT does
 * this, unlike the constant-radicand number-field case. Returns a Times[...] of
 * factors (owned by the caller), or NULL when no symbolic radical is present or
 * the input is out of scope.
 */
Expr* flint_parametric_sqrt_factor(const Expr* p);
Expr* flint_parametric_sqrt_factor_squarefree(const Expr* p);

/*
 * Extended GCD of two univariate polynomials a, b in `var` whose coefficients
 * lie in a parametric radical field Q(t_1..t_p)(sqrt k) (k a free symbol).
 * Represents Q(t.., sqrt k)[var] as gr_poly over FLINT's rational-function ring
 * fmpz_mpoly_q (sqrt k -> S, so the field is Q(t.., S)); gr_poly_xgcd does the
 * work — fast where the classical Euclidean xgcd over the radical field blows
 * up. Returns the Mathematica-shaped result List[g, List[u, v]] with
 * u*a + v*b == g (g monic over the field), or NULL when there is no symbolic
 * radical / var is the radicand / the input is out of scope.
 */
Expr* flint_parametric_field_xgcd(const Expr* a, const Expr* b, const Expr* var);

/*
 * Quotient/remainder of a divided by b in `var` over a parametric radical field
 * Q(t..)(sqrt k) — same gr_poly-over-fmpz_mpoly_q representation as the xgcd.
 * Returns List[quotient, remainder] with a == quotient*b + remainder, or NULL
 * when there is no symbolic radical / var is the radicand / out of scope.
 */
Expr* flint_parametric_field_divrem(const Expr* a, const Expr* b, const Expr* var);

/*
 * Cancel/Together a whole rational function `e` over a parametric radical field
 * Q(t..)(sqrt k) via fmpz_mpoly_q (stores it in lowest terms automatically).
 * Handles a Plus of fractions / nested fractions in one shot — the case the
 * num/den-extraction path drops to the slow QA path on. Returns reduced num/den,
 * or NULL out of scope.
 */
Expr* flint_parametric_field_normalize(const Expr* e);

/*
 * Together for a plain rational function over Q: combine into a single reduced
 * fraction via fmpz_mpoly_q, the fast path for the ordinary rational-in-symbols
 * case the algebraic/parametric normalizers decline. Returns the (expanded,
 * reduced) num/den Expr — matching the classical Together output — or NULL when
 * the input has no denominator to combine (a product/polynomial Together leaves
 * factored) or is not a plain rational over Q (symbolic/fractional power,
 * transcendental kernel). NULL without FLINT.
 */
Expr* flint_rational_together(const Expr* e);

/*
 * Cancel for a plain rational function over Q: reduce a single fraction's
 * num/den to lowest terms via fmpz_mpoly_q. Like flint_rational_together but
 * with Cancel's stricter gate — fires only when a denominator is present and NO
 * denominator sits inside a Plus (Cancel, unlike Together, leaves a sum of
 * fractions uncombined). Returns the (expanded, reduced) num/den Expr matching
 * classical Cancel, or NULL out of scope. NULL without FLINT.
 */
Expr* flint_rational_cancel(const Expr* e);

/*
 * Together / Cancel for a rational function whose coefficients live in one number
 * field K = Q(theta): rationals, AlgebraicNumber[theta,{..}] (all sharing one
 * theta), or, for the Gaussian field Q(i), bare Complex.  These are the paths the
 * plain-Q and Gaussian kernels above decline (they reject the AlgebraicNumber
 * representation).  The reduction runs natively over K[gens] via a self-
 * certifying polynomial GCD (univariate via gr_poly over the antic number-field
 * ring; multivariate via a modular fq_nmod GCD).  Every result is verified — the
 * cancelled fraction is checked to divide the input exactly over K — so the
 * function returns NULL (caller uses the generic path) whenever it cannot produce
 * a certified, fully-reduced answer.  NULL without FLINT.
 */
Expr* flint_field_together(const Expr* e);
Expr* flint_field_cancel(const Expr* e);

/* Apart[e, var] over one number field K (Gaussian or AlgebraicNumber
 * coefficients), one variable; NULL to decline. */
Expr* flint_field_apart(const Expr* e, const Expr* var);

/*
 * FLINT-native partial fraction decomposition over Q. Given a proper rational
 * R / (C * prod_i bases[i]^{ks[i]}) with the bases[] the distinct irreducible
 * factors of the denominator (Exprs), ks[] their multiplicities, C the numeric
 * content, and var the fraction variable name, returns the fractional part
 * sum_i sum_{j=1}^{ks[i]} A_{ij}/bases[i]^j (deg A_{ij} < deg bases[i]) as an
 * unsimplified Expr — the caller adds the polynomial part and lets the evaluator
 * canonicalise. Output matches the classical RowReduce Apart exactly. Computed
 * entirely in fmpq_poly (distinct-factor CRT split + p-adic expansion), so it
 * replaces the O(S^2+) symbolic Gaussian elimination for the pure-Q case.
 * Returns NULL when any operand carries another symbol / radical / fractional
 * power (the multivariate case keeps the classical path). NULL without FLINT.
 */
Expr* flint_apart_over_q(const Expr* R, const Expr* const* bases,
                         const int64_t* ks, int m,
                         const Expr* C, const char* var);

/*
 * Exact division a/b over the detected extension field. Returns the quotient, or
 * NULL when there is no algebraic generator or b ∤ a exactly (so Cancel's
 * divide-back can fall through to its classical path). NULL without FLINT.
 */
Expr* flint_extension_divexact(const Expr* a, const Expr* b);

/*
 * Reduce a rational expression over a genuine-algebraic parametric tower
 * K = Q(t_1..t_p)(alpha_1..alpha_r), where each generator alpha_l is a radical
 * Power[base, p/q] of ANY index q>=2 whose radicand carries a free symbol (cube
 * roots, polynomial / symbol radicands like (x(1-x)(1-k x))^(1/3), k^(1/3)) or a
 * root of unity (-1)^(p/q). K is modelled as Q[params,gens]/I with I generated by
 * the monic minimal polynomials (gen^q - radicand, Phi_{2Q}); ordering the
 * generators as the leading LEX variables makes them a Groebner basis, so
 * fmpz_mpoly_divrem_ideal gives the canonical normal form. Returns the integer 0
 * when the expression is identically zero in K — the rigorous route by which
 * Together/Cancel/Simplify collapse a verified-zero algebraic identity (e.g.
 * D[Integrate[f],x]-f) WITHOUT any numeric zero oracle — and NULL otherwise, so
 * callers keep their classical path for everything else. NULL without FLINT.
 * This is the parametric-algebraic regime the sqrt-only path (flint_parametric_*)
 * and the constant-radicand number-field path both reject. Never mutates `e`.
 */
Expr* flint_algebraic_field_normalize(const Expr* e);

/*
 * Canonical (rationalised) form of a rational expression over the same
 * genuine-algebraic tower K as flint_algebraic_field_normalize, computed by
 * inverting the denominator in K: K is a finite-dimensional Q(params)-vector
 * space, multiplication-by-denominator is a linear map, and solving that system
 * over Q(params) (gr fmpz_mpoly_q) yields N/D with the denominator rationalised
 * to Norm_{K/Q(params)}(D) — free of every radical/root-of-unity generator, the
 * numerator a reduced polynomial in the generators. Rigorous and complete when
 * the minimal polynomials are irreducible. This is the engine behind RootReduce.
 * Returns NULL when `e` has no algebraic generator, is out of scope, is a genuine
 * 0/0, or the multiplication map is singular. NULL without FLINT. Never mutates.
 */
Expr* flint_algebraic_field_canonical(const Expr* e);

/*
 * flint_algebraic_field_canonical with a cap on the algebraic dimension of K
 * (the product of the generator degrees; the plain entry point uses 256).
 * Bare-symbol radicands (x^(p/q)) cost no dimension: x -> t^L is substituted and
 * t is a transcendental parameter. Unlike the plain entry point, such a radical
 * may remain in the denominator (1/(1 + x^(1/3)) is returned as is). Simplify
 * uses this with a tighter cap.
 */
Expr* flint_algebraic_field_canonical_capped(const Expr* e, long maxdim);

/*
 * Combine an expression over the tower into a single fraction with the radicals
 * treated as free kernels (WL-faithful Together/Cancel — keeps radicals in the
 * denominator, does NOT rationalise): each Power[base, p/q] becomes gen^p and
 * the whole expression is put over a common denominator in lowest terms via
 * fmpz_mpoly_q, so radical common factors exposed by the p/q -> gen^p mapping
 * cancel. Generalises the sqrt-only flint_parametric_field_normalize to cube and
 * higher roots. Fires only when every radical generator is genuine (symbol/poly
 * radicand; a constant radical like Sqrt[2] is deferred to the number-field
 * path); roots of unity allowed. Returns NULL out of scope / without FLINT.
 */
Expr* flint_algebraic_field_together(const Expr* e);

/*
 * Unified reduction for the ratcanon rewrite (RATCANON_REWRITE_PLAN.md, Phase 3).
 * Reduce `frac` (num/den in generator symbols; transcendental generators are
 * free variables, the `n_alg` algebraic generators `alg_syms[i]` carry the
 * relation `relations[i] == 0`) to WL-faithful lowest terms: combine via
 * fmpz_mpoly_q, reduce num/den modulo the relation ideal (fmpz_mpoly_divrem_ideal,
 * algebraic generators ordered leading), re-canonicalise. Fully reduces the
 * free/transcendental and sum-of-conjugates algebraic cases; does NOT rationalize
 * and does NOT do the pre-formed-fraction field GCD (caller delegates). Returns a
 * fresh Expr in generator symbols, or NULL out of scope / FLINT absent. Never
 * mutates its arguments.
 */
Expr* flint_tower_reduce(const Expr* frac, const char* const* alg_syms,
                         const Expr* const* relations, int n_alg,
                         const char* const* elim_vars, int n_elim);

/*
 * Callback invoked once per monomial term by flint_linear_system_terms.
 *   base_exp[0..nbase-1] — exponents in the base variables (the row key).
 *   col                  — 0-based unknown column (0..nunk-1), or nunk for
 *                          the unknown-free (constant / RHS) part of the term.
 *   coeff                — the term's rational coefficient (borrowed; valid
 *                          only for the duration of the call).
 */
typedef void (*flint_lsys_term_fn)(const long* base_exp, int nbase,
                                   int col, const mpq_t coeff, void* user);

/*
 * Extract the coefficient structure of a linear system encoded as a single
 * polynomial `equation` that is linear in `unknowns` and polynomial over Q in
 * `vars`. Converts `equation` to one fmpq_mpoly over {vars ∪ unknowns} — FLINT
 * performs the (potentially large) product expansion far faster than a
 * hand-rolled mpq distributor — then invokes `cb` once per resulting monomial
 * term (see flint_lsys_term_fn). This is the fast replacement for a manual
 * distribute-and-accumulate pass over a nested Plus/Times equation tree.
 *
 * All of `vars` and `unknowns` must be distinct symbols. Returns 1 on success
 * (every term delivered to `cb`). Returns 0 WITHOUT invoking `cb` at all when:
 * FLINT is absent; a var/unknown is not a symbol or the two sets overlap;
 * `equation` contains a symbol outside vars∪unknowns, an inexact/irrational
 * coefficient, or a negative/symbolic power (i.e. it is not in Q[vars∪unknowns]);
 * or it is nonlinear in some unknown. The caller then falls back to its own
 * builder. Does not take ownership of any argument.
 */
int flint_linear_system_terms(const Expr* equation,
                              Expr* const* vars, int nvars,
                              Expr* const* unknowns, int nunk,
                              flint_lsys_term_fn cb, void* user);

/*
 * Multivariate division of `poly` by `divisors[0..ndiv-1]` over Q[vars] with a
 * standard monomial order, returning the cofactors and remainder that
 * PolynomialReduce needs: poly == sum_i quot[i]*divisors[i] + remainder, with
 * the remainder fully reduced.  `vars` are the variables in priority order
 * (vars[0] the most significant); `order_kind` selects 0 = Lexicographic,
 * 1 = DegreeLexicographic, 2 = DegreeReverseLexicographic (the orders FLINT
 * models natively).  On success returns 1 and fills *quot_out (a fresh malloc'd
 * array of `ndiv` Expr*, one quotient per divisor in input order — a zero
 * divisor yields 0) and *rem_out; the caller owns every returned Expr and the
 * array.  Returns 0 (caller falls back to the gb_divmod engine) when FLINT is
 * absent, a variable is not a symbol or repeats, all divisors are zero, or any
 * operand is not a polynomial over Q in exactly `vars`.  Never mutates inputs. */
int flint_polynomial_reduce(const Expr* poly, const Expr* const* divisors,
                            int ndiv, const Expr* const* vars, int nvars,
                            int order_kind, Expr*** quot_out, Expr** rem_out);

/* Modular univariate polynomial arithmetic over F_p (p a word-size prime),
 * backing PolynomialQuotient/Remainder/QuotientRemainder, PolynomialGCD and
 * PolynomialExtendedGCD under `Modulus -> p`. `a`, `b` must be univariate
 * polynomials over Q in the symbol `x`; coefficients are reduced mod p.
 *
 * flint_nmod_poly_divrem: which = 0 -> {Q, R} list, 1 -> Q only, 2 -> R only.
 * flint_nmod_poly_xgcd:   {g, {s, t}} with g monic and s*a + t*b == g in F_p[x].
 *
 * Each returns NULL -- caller uses the classical fallback -- when FLINT is
 * absent, `x` is not a symbol, p is not a word-size prime, an input is not a
 * univariate polynomial over Q in x, or a coefficient denominator is not
 * invertible mod p (and, for divrem, when the reduced divisor is zero). */
Expr* flint_nmod_poly_divrem(const Expr* a, const Expr* b, const Expr* x,
                             unsigned long p, int which);
/* flint_nmod_poly_factor_list: {{c,1},{f1,e1},...} over F_p, c the leading
 * coefficient and each fi monic irreducible; NULL if p is not a word-size prime,
 * the argument is not univariate in x over Z, or FLINT is absent. */
/* Factor (squarefree != 0: square-free factor) a polynomial over GF(m), m a
 * prime Integer Expr of any size, as {{c, 1}, {f1, e1}, ...} with c in [0, m)
 * and monic factors.  *status: 0 ok, 1 not a polynomial (decline), 2 a
 * coefficient denominator is divisible by m. */
Expr* flint_modular_factor_list(const Expr* p, const Expr* modulus,
                                int squarefree, int* status);
Expr* flint_nmod_poly_factor_list(const Expr* a, const Expr* x, unsigned long p);
Expr* flint_nmod_poly_xgcd(const Expr* a, const Expr* b, const Expr* x,
                           unsigned long p);

/* ------------------------------------------------------------------ *
 * TowerCRE: persistent multivariate rational-function-over-Q handles.
 *
 * A session (`tcre_new`) fixes an ordered list of generator symbols and holds
 * an arena of fmpz_mpoly_q values addressed by integer handles.  Arithmetic
 * stays in native canonical num/den form across a whole chain of ops -- Expr
 * is crossed only at `tcre_from_expr` (in) and `tcre_to_expr` (out) -- so the
 * ParallelMixedTower tower/residue substrate can carry its Q(gens) coefficients
 * without round-tripping each op through the generic evaluator (Charlwood
 * native-CRE build M1: K = Q).  Handles are never individually freed; the whole
 * arena is released by `tcre_free` (the per-integration lifetime of the tower).
 *
 * `tcre_from_expr` returns -1 when the expression is outside the {rational,
 * generators, +, *, /, integer power} grammar.  The binary ops and `tcre_deriv`
 * return a fresh handle, or -1 on a bad argument / zero divisor.  `tcre_deriv`
 * differentiates by a generator NAME (a name not among the generators gives 0).
 * Without FLINT every entry is a stub: `tcre_new` returns NULL and the rest
 * return -1 / NULL. */
typedef struct TowerCRE TowerCRE;
TowerCRE* tcre_new(const char* const* gens, int ngens);
void      tcre_free(TowerCRE* t);
int       tcre_from_expr(TowerCRE* t, const Expr* e);
Expr*     tcre_to_expr(TowerCRE* t, int h);
int       tcre_add(TowerCRE* t, int a, int b);
int       tcre_sub(TowerCRE* t, int a, int b);
int       tcre_mul(TowerCRE* t, int a, int b);
int       tcre_div(TowerCRE* t, int a, int b);
int       tcre_deriv(TowerCRE* t, int a, const char* varname);
int       tcre_is_zero(TowerCRE* t, int h);
int       tcre_equal(TowerCRE* t, int a, int b);

/* Reduced row echelon form of an r x c matrix (row-major `flat`) whose entries
 * are rational functions over Q of at least one symbol: fraction-free
 * Gauss-Jordan on fmpz_mpoly, rendered as a List-of-Lists Expr the caller owns.
 * NULL when an entry is out of that grammar or names a numeric constant (Pi,
 * GoldenRatio), or FLINT is absent.  Does not take ownership of `flat`. */
Expr* flint_mpoly_mat_rref(Expr** flat, int r, int c);

/* Registers the M1 scaffolding builtin(s). Called from core_init(). */
void flint_bridge_init(void);

#ifdef __cplusplus
}
#endif

#endif /* FLINT_BRIDGE_H */
