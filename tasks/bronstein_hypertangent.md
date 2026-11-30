# Native tangent / hyperbolic-tangent monomials in Method -> "Bronstein" (2026-11-30)

## Question asked

Does Bronstein's mixed algebraic-transcendental method handle Tan and Tanh as
native (hypertangent) extensions, or only through log-exp?

## Findings (before this work)

- `Integrate[f, x, Method -> "Bronstein"]` -> `Integrate`Bronstein` (src/calculus/integrate.c:2107)
  -> `Bronstein`BronsteinIntegrate` (src/internal/bronstein/Pipeline.m:433).
- First statement: `gt = brTrigFrontEnd[f]` (Pipeline.m:386) = `TrigToExp[f]` whenever f has
  any trig/hyperbolic head.  The whole .m pipeline (Tower.m) knows only kinds "Log"/"Exp"
  (`brAddMonomial`, Tower.m:113; `brCheckHeads` throws `Tower:trig` on any trig head, Tower.m:73).
  So in Method -> "Bronstein", Tan/Tanh are ALWAYS exponentials (over Q(i) for Tan).
- The radical-free remainder goes to `Integrate`RischTranscendental` (C), but it receives the
  TrigToExp'd integrand, so the C hypertangent code is bypassed.
- Native hypertangent code EXISTS in C, used by `Integrate`RischTranscendental` /
  plain `Integrate` on the un-rewritten integrand:
  - risch_hypertangent.c: IntegrateHypertangentPolynomial (§5.10 p.167), ResidueReduce,
    IntegrateHypertangent driver (p.172), IntegrateHypertanh (special t^2-1);
  - risch_coupled.c: CoupledDESystem (Ch. 8 via k(i)), CoupledDECancelTan,
    IntegrateHypertangentReduced (§5.10 p.169);
  - risch_trig_frontend.c: rt_hypertangent_case (single Tan/Cot/Tanh/Coth kernel);
  - risch_field_integrate.c:1142/1326: hypertangent tops in the multi-level field integrator;
  - RischDECertified accepts Tan kernels in its tower.
  None of it handles a radical.

## Plan (executed continuously)

1. Native front end `brNativeTrig*` (new file bronstein/Hypertangent.m), tried BEFORE TrigToExp:
   - rewrite Cot -> 1/Tan, Coth -> 1/Tanh, even powers of Sec/Sech -> (1 +- Tan^2/Tanh^2)^k;
   - eligible when the only trig heads left are Tan/Tanh, one argument each, not nested,
     no Log/Exp argument containing them, no complex constant, no Exp kernel beside Tanh;
   - otherwise (or on Decline/Unimplemented/Internal) fall back to the TrigToExp pipeline.
2. Radical-free eligible integrand: `Integrate`RischTranscendental` on the native form
   (hypertangent towers in C); verified; certificate from `Risch`ElementaryIntegralQ` False.
3. Tower kinds "Tan" (Dt = Da (1 + t^2)) and "Tanh" (Dt = Da (1 - t^2)), added on top of the
   Log/Exp tower (brNativeTowerAdd) under the flag brNativeTan.
4. Shape B (radical y^n = b(x) below the tower, hypertangent theta on top), component method
   for c Y, D Y = s Y:
   - Hermite reduction: generic (SplitSquarefreeFactor with the tower derivation makes
     1 + t^2 / t^2 - 1 special automatically);
   - residue criterion / Rothstein-Trager over k0 = k(Y) at the normal places: generic;
   - reduced (special) part, new: for each root alpha of the special polynomial
     (t = I with its conjugate for Tan; t = +-1 for Tanh), top multiplicity first,
     b in k(alpha) from the Risch DE  D b + (s - m lambda(alpha)) b = [h (t-alpha)^m](alpha),
     lambda = Dt/(t - alpha); NoSolution certified -> not elementary;
   - polynomial part, new: coefficients b_{n-1}..b_1 by division (no cancellation in
     degree >= 1 since deg Dt = 2), the t^1 equation a consistency condition (failure is a
     certificate: no logarithm contributes a weight-1 t^1 term), the t^0 coefficient one level
     down (brShapeBComponent).
5. Shape A with a hypertangent theta, single kernel: f = h(t) Dt with h algebraic in t:
   Trager in t (substitution t = Tan[u] / Tanh[u]); answer back-substituted and verified.
   Certificates transfer when u is rational in x (x(t) algebraic over C(ArcTan t)).
6. Shape A general, BCurve, BTower with a hypertangent: Unimplemented -> TrigToExp fallback.
7. Tests: tests/test_bronstein_hypertangent.c (user's example and siblings, Shape B elementary
   and certified non-elementary, Shape A substitution, fallback, cascade comparison).
8. Docs: docs/spec/builtins (Integrate Method -> "Bronstein"), changelog 2026-11-30.

## Review (v0.6929)

- Done: items 1-8.  Sites that the native route does not take throw a Decline (not
  Unimplemented): they are not gaps of the decided class, TrigToExp still decides them.
- Tests: bronstein_hypertangent_tests 93/93; all 34 bronstein*/risch_hypertangent/
  method_elementaryq/radical_simplify/zero_test suites pass (open-gaps register: G-pres-1,
  Sqrt[Tan[x]]'s Root-laden answer, closed and removed; coverage gate: every new routine
  called directly).
- Remaining of the 1990 scope, natively: Shape A over a hypertangent theta with more of x
  (x Sqrt[Tan[x]], Sqrt[x + Tan[x]]): its special places t = +-I need Puiseux expansions and
  residues over k(i) (Def 2.10/2.21 analogues for a nonlinear monomial); a radical inside a
  tangent's argument with more of x (Tan[Sqrt[x]]); BCurve/BTower with a tangent; two
  hypertangents below a radical (a lower Tanh in brRischDE kernels); Tan beside Tan[2x] or
  I (structure-theorem rewriting of dependent tangents); Tanh beside an exponential (rewrite
  via E^(2u)); Log/Exp of a tangent.  The C RDE over a tower with a tangent (its
  cancellation case, CoupledDECancelTan) is used only when a tangent is below the top.
