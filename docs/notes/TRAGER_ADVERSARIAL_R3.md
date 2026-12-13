# Trager integrator: adversarial review, round 3 (findings D01-D12)

Reviewed at v0.7123 (main 3a37e6526), 2026-12-13, macOS, shared machine (load ~10), so
times are indicative. Each probe ran as its own `./Mathilda -file` process under
`timeout` with an RSS watchdog. Every antiderivative was checked independently of
PossibleZeroQ: `D[F, x] - f` evaluated to 40 digits at six complex rational points
(parameters set to rationals), definite integrals compared against NIntegrate at 20-25
digits, and real continuity measured on dense grids and, where it mattered, at
high precision on either side of the suspect point. Elementarity was certified by
construction (see "Generators" at the end), so a NonElementary verdict on these inputs would be
false. FriCAS 1.3.6 was used where it finishes.

Severity order: wrong answer > false certificate > crash/hang > decline-where-decidable >
discontinuity > RootSum/bloat > perf.

---

## D01 (wrong answer). The value of a pinned-cut antiderivative at its own pin point q is wrong by 2 Pi c

**Status: fixed (d01).** The two-argument ArcTan proves the quadrant of exact arguments
(`flint_cert_real_sign`: ball arithmetic, then the minimal polynomial for an algebraic zero), so
v(q) = 0 is seen as 0. E1 and the (1 + x^2)^(1/4) family are right at every pin point. A machine
number exactly at q is evaluated on the cut (noise); see D10 for machine precision.

**Reproducer**
```
f = x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4);
F = Integrate[f, x, Method -> "Trager"];      (* 1973 leaves, steps UnitStep[-2 + x], UnitStep[-7 - x] *)
N[F /. x -> 2, 20]                    (* 0.32506837266038155397 *)
N[F /. x -> 2 - 10^-15, 20]           (* 0.48574169870211034849 *)
N[F /. x -> 2 + 10^-15, 20]           (* 0.48574169870211130563 *)
N[(F /. x -> 3) - (F /. x -> 2), 15]  (* 0.683595471708272 *)
NIntegrate[f, {x, 2, 3}, WorkingPrecision -> 20]   (* 0.52292214566654229939 *)
```
**Why it is wrong.** F is continuous on both sides of x = 2 and agrees with NIntegrate
(residual < 1e-30 at 2 +- 1e-6, 2 +- 1e-15). Only the point x = 2 is off, by
-0.1606733260 = -2 Pi c (c = 0.02557...). So F(b) - F(a) is wrong whenever an endpoint is the
pin point, and q is chosen to be a *simple rational*, the likeliest value a user plugs in.

The same defect in the (alpha x^2 + beta)/((3 x^4 - 4)(x^2 + 1)^(1/4)) family (pins at
q = -3/4, 3/4, 0), each about 11 s and 3291-3311 leaves:

| integrand | F(3/4) | F(3/4 +- 1e-9) |
|---|---|---|
| x^2/((1 + x^2)^(1/4) (3x^4 - 4)) | 0.0884602 | -0.0031038 |
| 1/((1 + x^2)^(1/4) (3x^4 - 4)) | -0.2398917 | -0.1605950 |
| (3 + x^2)/((1 + x^2)^(1/4) (3x^4 - 4)) | -0.8723923 | -0.7260660 |
| (2x^2 - 1)/(...) and (1 + x^2)^(3/4)/(3x^4 - 4) | correct | |

The same holds at q = -3/4. **Cause.** The comment in `pinnedTerm` says the value at q is
"that of the side the two-argument ArcTan takes there (ArcTan[-1, 0] = Pi), so the sum is
continuous at q too". But at q the second argument `B Q + A P` is zero only as an *unsimplified
radical expression* (here in 3^(1/4), Sqrt[3 + 2 Sqrt[3]], ...). `PossibleZeroQ` of it
returns False, and `N` gives `0.*^-15`, so ArcTan[neg, 0.*^-15] takes either sign. In E1 it
takes -Pi where the UnitStep[0] = 1 convention needs +Pi. The machine-precision value at the
pin q = 0 is also wrong in all five family members: the grid shows a 0.067-0.125 spike at
x = 0.0, while the 15-digit value there is correct.
**Where.** `src/internal/algebraic/RootSumPresent.m`, `pinnedTerm` (around line 1594): the second
argument should be exactly 0 at q (multiply out with the exact rho), or the step should take
the side explicitly, e.g. a Piecewise or a `UnitStep` with the value at q chosen to match.

## D02 (wrong answer). Limit of a pinned-cut answer at a pin point is wrong, even where the point value is right

**Status: fixed (d01, same cause as D01).** Limit's branch-cut layer (`cut_numeric_sign`) now proves
v(q) = 0 instead of reading N[v(q)], so the cut is seen and the side-continuous branch is used.

**Reproducer** (F as in D01)
```
N[Limit[F, x -> 2,  Direction -> -1]]   (* 0.325068   true 0.485742 *)
N[Limit[F, x -> -7, Direction -> -1]]   (* -4.24846   true -4.08779 *)
N[Limit[F, x -> -7, Direction -> 1]]    (* -4.08779   correct *)
N[F /. x -> -7, 30]                      (* -4.08779 correct *)
```
At x = -7 the point value is right, but the limit from above is 2 Pi c too low. Limit
evaluates the two-argument ArcTan *at* its cut and does not see that UnitStep makes up the
difference. `Limit[UnitStep[x-2], x->2, Direction->1]` = 0 and `Limit[ArcTan[-1, x-2], x->2, ...]`
= -Pi / Pi are each right in isolation. The sum `c ArcTan2(...) - 2 Pi c UnitStep(...)`,
whose arguments are radical expressions vanishing at q, is not handled. Series at q
inherits this. Any downstream use (Limit-based Newton-Leibniz, Series, plotting) is exposed.
**Where.** The pinned form itself, which places a two-argument ArcTan's cut *exactly* at a rational
point. The fix belongs in RootSumPresent (or in Limit's handling of ArcTan[u, v] when u < 0 and v -> 0).

## D03 (false certificate). The verifier is blind to the step correction: a wrong pinned answer passes `antiderivativeQ`

**Status: fixed (d03).** `RootSumPresent`StepCertificate` proves every step exactly (the jumps of all
summands at q, computed with `Internal`CertifiedSign`, add up to 0); the pinned cuts require it and
`antiderivativeQ` requires it of any answer with a step. `Fbad` (3 UnitStep) and the wrong side are
refused. Local to the step points: "no crossing elsewhere" is still the numeric RealJumps.

**Reproducer**
```
Fbad = F /. UnitStep[a_] :> 3 UnitStep[a];          (* F from D01 *)
PossibleZeroQ[D[Fbad, x] - f]                          (* True *)
D[UnitStep[x - 2], x]                                  (* Piecewise[{{Indeterminate, x == 2}}, 0] *)
```
Fbad jumps by -0.3196 at x = 2. `antiderivativeQ`, the only certificate (`Pipeline.m:1839`),
accepts every coefficient and sign of the step, and the wrong side as well. The step is
guarded only by the in-presentation `RealJumps` sampler (`continuousForm`: kept only when
`RealJumps` returns {}). That check is numeric, sample-based and machine-precision, the same
evaluation that gets D01 wrong. So the claim "verified by PossibleZeroQ" in the docs (SI2_EXAMPLES
E1, calculus.md) does not cover the part of the answer that pinned cuts add.
**Suggested check.** Verify the step exactly: at each q, the exact one-sided limits of the
ArcTan2 term differ by 2 Pi c (sign known from `inc`).

## D04 (wrong verdict, definite integral). False `Integrate::idiv` on a convergent integral

**Status: fixed (d04).** The complex-inside test reads the radicands' sign regions off their real
roots (it sampled 7 points and missed [4, 4.152)); ArcTanh argument poles are Newton-Leibniz
breakpoints; Limit no longer substitutes through a denominator that is an unsimplified zero at a
Root point. {4, 10}, {0, 4}, {-1/2, 4} all evaluate and match NIntegrate. The ArcTanh -> -1
conditioning is handled under D10.

**Reproducer**
```
Integrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], {x, 4, 10}]
(* Integrate::idiv: Integral of ... does not converge on {4, 10}.   (x3, then General::stop) *)
NIntegrate[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], {x, 4, 10}, WorkingPrecision -> 20]
(* 1.2234913738056252932 - 0.19550380646345384786 I *)
```
The only singularity in [4, 10] is the inverse-square-root branch point 4.15205. The pieces
work: {4, 5} gives 0.465920 - 0.195504 I and {5, 10} gives 0.757571 (both match NIntegrate).
`{x, 0, 4}` and `{x, -1/2, 4}` (radicand negative throughout, smooth imaginary integrand) return
unevaluated with no message (decline). 0.6-1.1 s each.
**Probable cause.** The Automatic antiderivative is
`-1/8 ArcTanh[Sqrt[r] (-781 + 528x - ...)/(10001 + 3124x^2 - ...)]`, whose argument u tends to -1
as x grows: u(5) = -0.998843, u(6) = -0.999968, u(8..10) = -1.00000 to six digits. Newton-Leibniz
(`src/calculus/integrate_newton_leibniz.c`) sees ArcTanh at its singular value numerically and
reports divergence. The Trager answer (a single Log) has no such defect. Two issues: the
Automatic real form is ill-conditioned (ArcTanh at u -> -1 loses all digits for large x),
and NL's singularity test trusts it.

## D05 (crash). Internal failure on a genus-1 plane curve over Q(Sqrt[2]); PowerMod::ninv leaks

**Status: fixed (d05) for the curve over Q(Sqrt[2]).** p = 7 is a bad prime (a coefficient of the
remainder is not 7-integral at Sqrt[2] = 3); the reduction now refuses it (`gfNonIntegral`) and the
search moves on, no message leaks; answered and verified on the curve. The parametric case 9
("integralBasis" over Q(Sqrt[2])(a)) now goes to the lift of D07 (`tragerCurveParamConstantsLift`),
which needs the curve over Q(Sqrt[2]) decided fast at each point; see D11.

**Reproducer** (elementary: the order-5 Kubert function pulled back by the birational map
X = x - Sqrt[2] y, Y = y. f8 was generated by `gcurve.m` case 8, see Generators)
```
F8 = -4 - 4*x + 7*x^2 - 4*x^3 + 4*Sqrt[2]*y - 14*Sqrt[2]*x*y + 12*Sqrt[2]*x^2*y + 18*y^2 - 24*x*y^2 + 8*Sqrt[2]*y^3;
f8 = ((376/10235 - (72*Sqrt[2])/10235)*(31136 + 38540*Sqrt[2] + 6656*x - 25380*Sqrt[2]*x - 24824*x^2 + 10011*Sqrt[2]*x^2 + 16376*x^3 + 60552*y + 18912*Sqrt[2]*y - 55596*x*y + 9040*Sqrt[2]*x*y + 8208*x^2*y - 27696*Sqrt[2]*x^2*y + 7344*y^2 + 15082*Sqrt[2]*y^2 + 15120*x*y^2 - 9648*Sqrt[2]*x*y^2))/((2 - Sqrt[2])*(6216 + 3884*Sqrt[2] + 680*x + 860*Sqrt[2]*x - 1438*x^2 - 2333*Sqrt[2]*x^2 - 352*x^3 + 1048*Sqrt[2]*x^3 + 512*x^4 + 7496*y + 5528*Sqrt[2]*y + 3188*x*y + 124*Sqrt[2]*x*y - 5008*x^2*y - 336*Sqrt[2]*x^2*y + 1280*x^3*y - 128*Sqrt[2]*x^3*y + 2044*y^2 + 1434*Sqrt[2]*y^2 - 1760*x*y^2 + 352*Sqrt[2]*x*y^2 - 1536*x^2*y^2 - 1664*Sqrt[2]*x^2*y^2));
Integrate`Trager[x, x];  (* load *)
Trager`TragerIntegrateCurve[f8, {F8, y}, x]
(* PowerMod::ninv: 749714672 is not invertible modulo 7.  (x3)
   {"failed", "internal: generalModPRemainderNotPolynomial"}   2.4 s *)
```
The same function on the curve over Q (X = x - y) is answered in 0.37 s
(`Log[...]/15`, exact check True). With a parameter added (Kubert t = a, X = x - Sqrt[2] y,
gcurve.m case 9) it fails at once with `{"failed", "integralBasis"}`. The usage string says
algebraic-number coefficients are declared as the constant field, so this input is in scope.
A PowerMod message also leaks to the user, so the reduction mod p is not muted and a bad
prime is not skipped.
**Where.** The mod-p torsion and remainder code of the general engine over K0 = Q(theta)
(`TorsionModP.m` / `TorsionGeneral.m`, the producer of `generalModPRemainderNotPolynomial`): the
reduction of Sqrt[2]-coefficients mod 7 hits a non-invertible denominator (749714672 = 7 * 107102096).
That prime should be rejected as bad, not abort the run.

## D06 (hang). A parametric elliptic integral on a plane-cubic model times out; the radical model takes 1-2 s

**Status: fixed (d06).** Two causes, profiled: the Hermite forms over Q(a)[z] (the Euclidean
remainder sequence over the rational function field: one 12 x 3 form took 6.3 s) and the ideal
power I^5 over Q(a) (entries of degree ~30 in a, idealPower > 400 s). Now `ff_hnf_param`
(specialisation + reconstruction, certified over Q(theta)(a); 0.08 s) and the generator of
N0 delta lifted from specialisations (verified by the log part's residual). Case 4: 8.5 s, case 7
(times b: the constant factor is taken out): 8.4 s, both verified on the curve.

**Reproducer** (gcurve.m case 4: order-5 Kubert family t = a, X = x - y, Y = y; f4 is printed in
full by the generator, 765 leaves)
```
F4 = -a^2 + 2 a x - 2 a^2 x - x^2 + 6 a x^2 - a^2 x^2 - 4 x^3 - 2 a y + 2 a^2 y + 2 x y - 12 a x y
     + 2 a^2 x y + 12 x^2 y + 3 y^2 + 6 a y^2 - a^2 y^2 - 12 x y^2 + 4 y^3;
Trager`TragerIntegrateCurve[f4, {F4, y}, x]      (* $Timeout at 280 s, CPU-bound *)
```
The same differential on Y^2 = C(X) (the radical model, kub3.m `{5, a, 1}`) is answered in
1.2-1.5 s, and at a = 2 on this plane model in 0.37 s. Case 7 (the same differential times a
second parameter b) also times out. This is not the documented 10-20x of the nr/gp families
(TRAGER_PARAMETERS 33.5): it is more than 200x and unbounded. Not profiled. The likely suspects are the
record over Q(a) (Round 2) and the residue/divisor ideals over Q(a)[z], as in the 33.5
timeout.

## D07 (decline where decidable). Elementary integrands over Q(Sqrt[2])(a) and Q(i)(a) decline or time out when the logarithm is not visible

**Status: fixed (d07).** The torsion tests land in Q(theta): at the points a = v the
number-field engine decides the integrand, and the answer's normalised pieces (one logand per
coefficient, the algebraic part; coordinates on the power basis of Q(theta)) are reconstructed as
rational functions of a and proved by antiderivativeQ (`tragerParamConstantsLift`; on curves
`tragerCurveParamConstantsLift`). Orders 4/5 at a + Sqrt[2]: 2.6 s / 6.5 s; at a + I: 2.2 s / 4.7 s,
all proved. A nested radical beside parameter and constants (33.6 item 1) is still not reached.

**Reproducer** (kub3.m: the order-4/5 Kubert integrand for t = a + Sqrt[2], put in the canonical
form A(x) + B(x)/Y by rationalising, so that no logand appears in a denominator)
```
$tests = {{4, a + Sqrt[2], 1}};  Get["kub3.m"]
(* Integrate::incomplete ... {implementation incomplete, symbolic parameters together with radical
   constants or I: not elementary when the constants are taken as parameters, which proves nothing
   at their values}   1.2 s *)
$tests = {{5, a + Sqrt[2], 1}}   (* same verdict, 30 s *)
$tests = {{4, a + I, 1}}         (* $Timeout at 255 s *)
```
Controls: t = a (0.6-4.9 s), t = 1 + Sqrt[2] (0.8-1.4 s), t = a with a Sqrt[2] or I factor (1.5 s),
all answered. With the logand visible (`D[Log[...]/4]` with a -> a + Sqrt[2]) the own-logarithm
screen answers in 0.2 s. With constants as parameters (s for Sqrt[2]) the canonical
form has used s^2 = 2, so the s-family is no longer a torsion family, and the engine lands on
the special locus of 33.4 / 33.6 item 2. That item is "known open", but this shows the locus
is not exotic. *Any* elementary parametric integrand whose algebraic-constant coefficients have
been expanded (the normal form a user or Simplify produces) lands on it. It is the generic case
for algebraic constants beside parameters, not a measure-zero corner.

## D08 (discontinuity). Method -> "Trager" answer jumps on x < -1 for 1/(x (1 + x^3)^(1/3))

**Status: fixed for the reproducer (d08).** `complexStretchForm`: arguments in the radical alone,
logands split into factors, ArcTan halved and rotated to a linear argument, kept when verified with
fewer jumps on the complex stretch. 1/(x (1 + x^3)^(1/3)) is continuous on x < -1 (matches
NIntegrate). x/(1 + x^3)^(2/3) across the branch point x = -1 is not reached (answer not a function
of x^3 and y alone).

**Reproducer**
```
f = 1/(x (1 + x^3)^(1/3)); F = Integrate[f, x, Method -> "Trager"];
N[(F /. x -> -12/10) - (F /. x -> -13/10), 15]   (* 0.866047857516846 - 0.976440115407050 I *)
NIntegrate[f, {x, -13/10, -12/10}, WorkingPrecision -> 20]   (* -0.0408518246 + 0.0707574358 I *)
```
The difference, 0.9069 - 1.0472 I = Pi/(2 Sqrt[3]) - I Pi/3, is a jump near x = -2^(1/3), where the
ArcTan argument's denominator vanishes. On x < -1 the principal cube root is complex but
continuous along the real line, so the integrand is continuous there. The Automatic answer
(`ArcTan[1/Sqrt[3] + 2 (1 + x^3)^(1/3)/Sqrt[3]]/Sqrt[3] + ...`) has no jump. Newton-Leibniz
still gets `Integrate[f, {x, -3, -11/10}]` right. The presentation's continuity repair only runs
where f is real (`presentContinuous` / `domainSample`), so the Trager form is left with a
removable-by-rotation cut on a segment where it could easily be continuous. Similar near-x = -1
behaviour for x/(1 + x^3)^(2/3).

## D09 (RootSum where a real form exists). Cubic residue fields stay RootSums, even pure cubes

**Status: fixed for cubics (d09).** The screen's `ldPresent` now presents RootSums of any degree
and keeps a RootSum-free real form whatever its size; `ExplicitRoots` writes rational cubics out
(Cardano's real root with formal radicals for one real root, Viete's angles for three). x^3 + 2,
c^3 - c - 1 and c^3 - 3c - 1 are real forms, verified. The quartic c^4 + c - 1 (two real roots) is
still a RootSum (no Ferrari resolvent).

The integrand is the sum over roots c of p of c d/dx Log[A + c] (rs.m), elementary by construction.
Every answer below verifies:
```
f = (2 + 6 x^2 + 12 x (x + x^3)^(2/3))/(2 (x + x^3)^(2/3) + x^6 (x + x^3)^(2/3) + 3 x^4 (x + x^3)
     + 3 x^2 (x + x^3)^(4/3) + (x + x^3)^(5/3));
Integrate[f, x, Method -> "Trager"]   (* RootSum[2 + #1^3 &, -(Log[x^2 + (x + x^3)^(1/3) - #1] #1) &] *)
Integrate[f, x]                       (* the same RootSum *)
```
The residues are -2^(1/3) times the cube roots of unity: one real Log plus one ArcTan, all in
radicals. Also left as RootSums: p = c^3 - c - 1 and c^4 + c - 1 on Sqrt[x^3 + 1] (one or two
real roots, so a Log + ArcTan form with Root objects exists), and the casus irreducibilis
c^3 - 3c - 1 on Sqrt[x^3 + 1] and on Sqrt[x^4 + 1] (three real Logs; v0.7119 writes such cube
roots with Cos/Sin, but the path is not reached here). Automatic is worse: two RootSums each,
for example `RootSum[-1 - #1 + #1^3 &, ...]/2 + RootSum[-1/8 - #1/4 + #1^3 &, ...]`. Quadratic residues
are fine (c^2 + c + 3 on (x^4 + 1)^(1/4) gives ArcTan + Log, 76 leaves). Kauers gives the same RootSums.
**Where.** `RootSumPresent.m`: the real-form writer appears to give up on cubic residue polynomials
over Q.

## D10 (bloat and ill-conditioning). Pinned-cut answers have 3300 leaves and lose all accuracy in machine precision

**Status: open.** Cause found: E1's family carries an ArcTanh[P/Q] whose norm Q^2 - P^2 has the
content (3 x^2 - 2 Sqrt[3])^12 in y, so P/Q -> 1 like (x - x0)^12 and 1 - P/Q underflows the machine
mantissa within 0.05 of the pole (1 - P/Q = 10^-29 at x = -1.084). The well-conditioned spelling,
(1/2) Log[(Q + P)^2] - (1/2) Log[Q^2 - P^2] with the norm factored, was built and verified for the
other ArcTanh of that answer; for this one the rest of the norm is not a unit (its zeros are not among
the poles and radicands of f), and factoring it exactly needs canonical arithmetic over the nested
constant field Q(Sqrt[2], 3^(1/4), (285 + 554 Sqrt[3])^(1/4)). The pass also changed the Automatic
answer of D04 in a way that broke its Newton-Leibniz value on the complex stretch [0, 4], and cost
time under the Goursat budgets, so it was not committed. The pinned-cut bloat (the rotation constants
P(q)/Q(q) in K(y(q))) is unchanged. The exact values and limits at the pins are right (D01/D02).

```
f = (3 + x^2)/((1 + x^2)^(1/4) (3 x^4 - 4)); F = Integrate[f, x, Method -> "Trager"];   (* 3309 leaves, 11 s *)
N[F /. x -> -1.084]      (* 0.770483          F to 30 digits: 1.398213... *)
N[F /. x -> -1.08]       (* 0.795341 - 0.0602943 I  (spurious imaginary part); true 1.524299 *)
```
Error up to 0.75 (50%) on a 0.03-wide window by the pole x = -(4/3)^(1/4). A Plot of F is
wrong there. The exact (high-precision) values are correct (D[F] and differences against NIntegrate
check). The E1 answer is 1973 leaves against 952 before pinning (SI2_EXAMPLES). The Automatic
Chebyshev form of D04 (ArcTanh with argument -> -1) is the same kind of conditioning problem.

## D11 (perf)

**Status: open (profiled).** 44.8 s in this tree (117 s in the review under heavier load; 0.75 s at
t = 2). The largest stage is the canonical form of the integrand over Q(Sqrt[2]) (10.5 s:
Together with Extension -> Automatic on the order-7 Kubert integrand), then the route, the
residue polynomial and the presentation. Combining in the primitive element without cancellation
(tragerCombineConstNF) took the total to 19 s but its answer did not verify (a zero left
uncombined derails the reduction), so it is not used; a canonical form over Q[t]/(mu) with exact
cancellation is the fix that remains. D05's parametric case 9 (lifted from points over Q(Sqrt[2]),
each ~6.7 s) waits on the same speed.

| input | time | note |
|---|---|---|
| order-7 Kubert integrand, t = 1 + Sqrt[2] (kub3.m `{7, 1 + Sqrt[2], 1}`) | 117 s | t = 2: 0.75 s; t = Sqrt[2] (order 5): 0.77 s |
| E1 x^4 (x^2 - 1)^(1/4)/(3x^4 - 4) | 8.3-9.2 s | pinned cuts |
| (alpha x^2 + beta)/((3x^4 - 4)(x^2 + 1)^(1/4)) | 10-12 s | pinned cuts, 3300 leaves |
| (x^6 - 1)^(1/6)/x^2, Trager | 7.0 s | TragerKauers 0.45 s, Automatic 0.0 s |
| x/(x^5 + 1)^(2/5), Trager / Kauers | 5.2 / 4.6 s | Automatic 0.02 s |
| Chebyshev pullback x -> (2x+1)/(x^2+1) | 1.2 s, 1342 leaves | the answer is (1/8) Log of a polynomial in phi |

## D12 (cosmetic)

**Status: fixed (d12).** `tidyCoefficients` at TragerIntegrate's outermost entry: `Log[...]/3` and
`-Log[x^3]/3 + Log[...]/3`. N of a 1-D Integrate proved divergent (integrate_conv_certify) stays
unevaluated; NIntegrate of an exact algebraic integrand proved divergent warns `NIntegrate::idiv`
(it was silent) and keeps its estimate, as the reference semantics of a divergent NIntegrate do.

- `Integrate[(1 + Sqrt[2])/(x Sqrt[x^3 + 3 + 2 Sqrt[2]]), x, Method -> "Trager"]` carries the
  factor `(-1 + Sqrt[2]) (1 + Sqrt[2])` (= 1) unsimplified.
- `Integrate[(a + Sqrt[2])/(x Sqrt[x^3 + (a + Sqrt[2])^2]), x, Method -> "Trager"]` returns
  `((Sqrt[2] + a) (-(Log[x^3]/(Sqrt[2] + a)) + Log[...]/(Sqrt[2] + a)))/3`: the factor cancels.
- Aside (not Trager): `N[Integrate[f, {x, 1, 2}]]` for the divergent E1 integral (pole at
  (4/3)^(1/4)) prints `N::meprec` and returns 0.5. The same for {1, 3} (1.) and {1, 9} (5.8).

---

## What held up (coverage)

- **Classical tests**: Chebyshev x/Sqrt[x^4 + 10x^2 - 96x - 71] (elementary) and -72 (NonElementary);
  Davenport (1 + x^2)/((1 - x^2) Sqrt[1 + x^4]), (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]); x/Sqrt[1 - x^3];
  Abel-type (3x - 1)/((x + 1) Sqrt[x^3 - x + 1]); 1/(x (x^3 + 1)^(1/3)), x/(x^3 + 1)^(2/3), (x^4 + 1)^(-1/4),
  1/(x^2 (x^4 + 1)^(3/4)), Sqrt[x + Sqrt[x^2 + 1]]/x, 1/Sqrt[1 + Sqrt[x]], 1/((x^2 + 1) Sqrt[x^2 - 1]),
  Bronstein's (2x^8 + 1) Sqrt[x^8 + 1]/(x^17 + 2x^9 + x), (x^6 - 1)^(1/6)/x^2, (1 + x^6)^(-1/6), (x^5 - 1)^(1/5)/x^2,
  x/(x^5 + 1)^(2/5), 1/(x Sqrt[x^5 + 1]), and others. All answers are correct to 40 digits at complex points.
  Every NonElementary claim cross-checked with FriCAS agreed (x^2/((x^4 - 1)(x^4 + 1)^(1/4)),
  the first-try Kubert y_P/(x Y) integrands, which FriCAS also leaves unevaluated).
- **Large-order torsion, by construction** (Miller functions on Kubert curves, f = (1/N) d log g):
  orders N = 5, 7, 8, 9, 10, 12 at t = 2, -1/2, 3/5, 1/7, also put in the hidden A + B/Y form,
  times Sqrt[3], I, 1/7, and t = Sqrt[2], 1 + Sqrt[2]. No false NonElementary, all correct.
  **Symbolic t** (N = 4, 5, 6, 7 over Q(a), up to 44000-leaf integrands): all answered and correct,
  0.6-4.9 s.
- **Pullbacks** by rational maps of degree 2-3 (genus 2-3 radicals, x -> (x^2+3)/(x+1), x^2 + x,
  1/(x^2 - 2), x^3 + 1, (2x+1)/(x^2+1), x^2 + 1/x, x + 1/x^2, (x^2+1)/(x-1) of E1). Also by
  algebraic maps producing nested radicals and composita: Sqrt[x], Sqrt[x] + 1, x^(1/3), Sqrt[x] + Sqrt[2],
  Sqrt[x^2 + 1], (x^3 + 1)^(1/3), Sqrt[x] + x^(1/3), I Sqrt[x], and with parameter t = a. All correct,
  0.7-11 s.
- **General plane curves** (`TragerIntegrateCurve`, curves not radicals, non-monic,
  (x^2 + 1) y^3 + y + x): log combinations with Sqrt[2], Sqrt[3], I residues and algebraic parts.
  Also Kubert functions on birational plane-cubic models of orders 5, 7, 9, 12, including a
  degree-6-in-y model. All correct, exact check True, 0.06-1.6 s.
- **Residue fields**: cubic/quartic/quintic residue polynomials (S3, C3, S4, S5) all verify (D09 is
  presentation only).
- **Definite integrals** through Trager answers (16 intervals: through branch points, through E1's
  pinned steps {3/2, 5/2}, {2, 10}, {3/2, 2}, {-8, -6}, {-7, -2}, {-8, -7}, {-7, -3}, and over complex-valued
  stretches): all agree with NIntegrate to 12 digits except D04. Divergent intervals across a pole
  of E1 are correctly refused.
- **Method agreement**: Trager / TragerKauers / Automatic on 17 integrands. Verdicts agree, every
  answer verifies; Kauers is never NonElementary where Trager answers.
- **Session/order dependence**: 12 integrands (radical, pinned, parametric, nested-with-constant)
  run forward and reversed in one session. Identical outputs (hashes equal).
- **Parametric special locus with constants** b/(x Sqrt[x^3 + b^2]) at b = a + Sqrt[2] (expanded and
  not), a Sqrt[2], 1 + Sqrt[2], a + I, a + 2^(1/3): all answered (0.1-0.5 s).
- **Random corpus vs FriCAS** (44 integrands: third-kind with radical index 3-6, products of
  quadratics under a 4th root, genus-2 square roots; `tools/trager_fricas_stress.py --corpus`):
  no DISAGREE, no WRONG. FriCAS confirmed 9 (2 elem, 7 nonelem) and timed out on the other 35,
  which Mathilda decides NonElementary in under 1 s each (unconfirmed).

## Generators (to rebuild the reproducers)

```
(* Miller function with divisor N(P) - N(O) on Y^2 = x^3 + A2 x^2 + A4 x + A6 *)
ecAdd[{A2_, A4_, A6_}, P_, Q_] := Module[{x1, y1, x2, y2, lam, x3},
  If[P === None, Return[Q]]; If[Q === None, Return[P]]; {x1, y1} = P; {x2, y2} = Q;
  If[Together[x1 - x2] === 0 && Together[y1 + y2] === 0, Return[None]];
  lam = Together[If[Together[x1 - x2] === 0, (3 x1^2 + 2 A2 x1 + A4)/(2 y1), (y2 - y1)/(x2 - x1)]];
  x3 = Together[lam^2 - A2 - x1 - x2]; {x3, Together[-(y1 + lam (x3 - x1))]}];
ecLine[{A2_, A4_, A6_}, P_, Q_, xx_, YY_] := Module[{x1, y1, x2, y2, lam}, {x1, y1} = P; {x2, y2} = Q;
  If[Together[x1 - x2] === 0 && Together[y1 + y2] === 0, Return[xx - x1]];
  lam = Together[If[Together[x1 - x2] === 0, (3 x1^2 + 2 A2 x1 + A4)/(2 y1), (y2 - y1)/(x2 - x1)]];
  YY - y1 - lam (xx - x1)];
millerG[cs_, P_, N_, xx_, YY_] := Module[{g = 1, T = P, T2},
  Do[T2 = ecAdd[cs, T, P]; g = g ecLine[cs, T, P, xx, YY]/If[T2 === None, 1, xx - T2[[1]]]; T = T2, {N - 1}]; g];
(* Kubert family: y^2 + (1-c) x y - b y = x^3 - b x^2, P = (0,0) of order N *)
kubCurve[N_, t_] := Module[{b, c, a1, C},
  {b, c} = Switch[N, 4, {t, 0}, 5, {t, t}, 6, {t + t^2, t}, 7, {t^3 - t^2, t^2 - t},
    8, {(2 t - 1) (t - 1), (2 t - 1) (t - 1)/t}, 9, {t^2 (t - 1) (t^2 - t + 1), t^2 (t - 1)}];
  a1 = 1 - c; C = Expand[Together[x^3 - b x^2 + (a1 x - b)^2/4]];
  {Together[{Coefficient[C, x, 2], Coefficient[C, x, 1], Coefficient[C, x, 0]}], C, {0, Together[-b/2]}}];
kubIntegrand[N_, t_] := Module[{cs, C, P, g, Yv}, {cs, C, P} = kubCurve[N, t];
  g = millerG[cs, P, N, x, Yv];
  Together[D[g, x] + D[g, Yv] D[Sqrt[C], x] /. Yv -> Sqrt[C]]/(N (g /. Yv -> Sqrt[C]))];
(* the hidden form A(x) + B(x)/Sqrt[C] (D07): rationalise by the conjugate in Yv, reduce Yv^2 -> C *)
(* plane-cubic models (D05, D06): F = Numerator[Together[y^2 - C(x - s y)]], g(X -> x - s y, Yv -> y),
   f = (D[g, x] + D[g, y] y')/(N g) with y' = -F_x/F_y, reduced mod F *)
(* residue-field family (D09): f = A' (n + A p'(-A)/p(-A)), n = deg p, = Sum_{p(c)=0} c d/dx Log[A + c] *)
```
