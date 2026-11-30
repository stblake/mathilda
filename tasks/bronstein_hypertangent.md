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

## Follow-up: the remaining tangent cases (v0.6931 fix, v0.6932)

Question: close what still declined to TrigToExp (answers in exponentials), natively.

Done:
1. Shape A with one tangent theta in the radicand and more of x: `brHTShapeA`, the
   algebraic part `D b + s b = c` over k(theta) by `Risch`RischDECertified` with the
   tangent at the top of its tower (the cancellation case: s has theta-degree 1 when theta
   divides G, NoCancel3 at the resonant degree / PolyRischDECancelTan -- that C path was
   only reachable from the C integrator before). A component without a solution may have
   logs: Decline, never a certificate.
2. Shape B with any number of hypertangents, anywhere in the tower (brHTTowerCheck relaxed;
   brShapeBComponent already recursed through brHTComponent).
3. Radical in a tangent's argument on a genus-0 curve: brGenus0Flatten admits Tan kernels,
   the parametrised integrand goes to the C hypertangent Risch in u (brCurveCanon now
   canonicalises trig kernels of the answer).
4. Front end: brHTDependentRewrite (Tan[n w] rational in Tan[w]), brHTTanhExpRewrite
   (Tanh[v] with E^(2v) dependent on f's exponentials -> exponentials; independent ones
   stay monomials), brHTParityRewrite (Sin/Cos of even total degree), brHTIndependentQ
   (exact Q-linear relations between arguments), brHTComplexSplit / brHTComplexIntegrate
   (f = A + I B; elementary iff both, by conjugation).
5. Log/Exp of a tangent: admitted for the radical-free C path and the kernel substitution;
   in a tower with a radical, brHTAddKernels declines (the Log/Exp tower is built first,
   so the tangent would be an opaque atom: that gave a false certificate for
   D[Sqrt[x] E^Tan[x], x] during development).
6. Everything else: brHTMoebiusIntegrate, theta = E^(2 i u) = (1 + i t)/(1 - i t), the same
   differential field over Q(i) (Bronstein p.166; the C integrator's rt_field_mobius does
   this for a split tangent top). Answers written back (brHTMoebiusBack, integer
   combinations of several kernels' exponents by brHTIntegerCombination) and presented real
   (brHTRealPart, brPresentable, brHTPresent, brHTTidy).
7. Bug fixed (v0.6931): brHTPolyPart read b_2 from a table holding b_0, b_1 when the
   polynomial part had degree 0 -> Missing =!= 0 -> false certificate
   (D[Sqrt[x] Tanh[x]^2/(1 + Tanh[x]^2), x], v0.6929).

Verification: bronstein_hypertangent_tests 210/210; the 80 bronstein*/trager*/risch*/
integrate* unit suites pass; a 151-integrand soundness battery (D of products of 8 radical
forms and 19 tangent expressions): 144 verified, 8 undecided, 0 false certificates, 0 wrong
answers; 42 integrands compared against v0.6929: the same decision on every one it decided,
3 more decided (Log[Tan[x]] family), cleaner forms on 9.

Open (tests/bronstein_paper/open_gaps.m G-ht-1..4): a tangent beside a log of a genus-1
radical (BTower over Q(i), OL2); Shape A over two tangents (special value over k(y));
a radical of a tangent inside a log (radical mid-tower, G-mid-1); Tan[x] beside Tan[x + 1]
(the constant Tan[1]). Also: two radicals (Tan[Sqrt[x]] Sqrt[Tan[x]], non-cyclic Kummer),
a radical-free integrand in Sin/Cos alone keeps its TrigToExp presentation by choice.
