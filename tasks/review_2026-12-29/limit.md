# Adversarial review of `Limit` (Mathilda, binary of 2026-12-29, HEAD f8e8dfd39 / v0.7547)

Scratch area: `/private/tmp/claude-501/s/438067011849/scratchpad/review_limit/`
(`probes_*.txt` hold the probes, `out_*.txt` hold the raw outputs, `run.sh` runs each probe in its own process under `timeout 30`, with `TimeConstrained[..., 20]` inside.)

Truth for every finding below comes from a derivation. Each was then checked numerically with mpmath at 60 to 3000 digits. The reference CAS was consulted only as a hint, and where it is quoted it agrees with the derivation. About 700 probes ran in 19 categories. There were no crashes. `leaks --atExit` over a mixed batch of probes reported 0 leaks.

---

## Ranked findings

### WRONG answers (soundness)

#### W1. A complex `Direction` is computed as the real limit, then conjugated. The sign of the direction is ignored. (Severity: critical)

```
Limit[I + x, x->0, Direction->I]          -> -I        (true: I)
Limit[Exp[I x], x->1, Direction->I]       -> E^(-I)    (true: E^I)
Limit[x, x->I, Direction->-I]             -> -I        (true: I)
Limit[Log[x], x->-1, Direction->-I]       -> -I Pi     (true: I Pi; Direction->I gives -I Pi, the same answer)
Limit[Sqrt[x], x->-1, Direction->-I]      -> -I        (true: I)
Limit[Sqrt[x], x->-4, Direction->I]       -> 2 I       (true: -2 I)
Limit[Sqrt[x], x->-4, Direction->2 I]     -> 2 I       (true: -2 I)
Limit[ArcSin[x], x->2, Direction->-I]     -> ArcSin[2] (true: Pi - ArcSin[2] = Pi/2 + 1.31696 I)
Limit[Exp[-1/x^2], x->0, Direction->I]    -> 0         (true: Infinity)
Limit[Abs[x]/x, x->0, Direction->I]       -> Indeterminate (true: I)
Limit[Log[x]-Log[-x], x->0, Direction->I] -> Indeterminate (true: -I Pi)
Limit[Sqrt[x]/Sqrt[-x], x->0, Direction->-I] -> Indeterminate (true: I)
Limit[Log[x], x->-1, Direction->1-I]      -> unevaluated (true: I Pi)
```
Convention: `Direction -> d` approaches along x = a - d t as t -> 0+. This matches the documented FromAbove = -1 / FromBelow = +1, and the reference CAS gives `Limit[1/x,x->0,Direction->-I] = DirectedInfinity[-I]`. Numeric checks: `I + (-I t)` gives I. Log(-1 + i 10^-30) = +iπ. `exp(-1/(-0.1 i)^2) = 2.7e43`. Mathilda's own `N[...]` agrees with the true values, e.g. `N[ArcSin[2 + I 10^-8]] = 1.5708 + 1.31696 I`.

Root cause, in `src/calculus/limit.c`:
- `parse_direction` (limit.c:770-774) maps *every* imaginary direction (I, -I, 2I, -2I) to one tag, `LIMIT_DIR_IMAGINARY`, so the sign and the ray are lost. A direction that is not purely imaginary (1-I) is rejected outright.
- `builtin_limit_impl` (limit.c:7745-7765) computes the **real two-sided** limit (`inner_dir = LIMIT_DIR_TWOSIDED`), then "flips the imaginary part" of the *whole result* with `conjugate_imaginary(base)` whenever it contains `I`. That is only right for one shape: Sqrt or Log on its branch cut, approached from the side opposite the principal value. Every analytic function with a complex value comes out conjugated.

Fix direction: substitute x = a - d·s for real s -> 0+ and compute the one-sided limit in s. `dp_ray_limit` at limit.c:7550 already does exactly this. Use it for every complex `Direction`, delete the conjugation post-pass, and accept any nonzero complex d.

#### W2. `Direction -> Complexes`: every value that contains I is called Indeterminate, and essential singularities are missed. (Severity: critical)
```
Limit[x + I, x->0, Direction->Complexes]          -> Indeterminate  (true: I)
Limit[Exp[I x], x->1, Direction->Complexes]       -> Indeterminate  (true: E^I)
Limit[x Sin[1/x], x->0, Direction->Complexes]     -> 0              (true: Indeterminate; on x = i t, Sin[1/(i t)] = -i sinh(1/t))
Limit[Exp[-1/x^2], x->0, Direction->Complexes]    -> 0              (true: Indeterminate; Exp[+1/t^2] -> oo on the imaginary axis)
```
Root cause: limit.c:7767-7782. The real two-sided result is post-processed: "contains I -> Indeterminate", "+-Infinity -> ComplexInfinity", and "otherwise pass through". The real-axis limit of an essential singularity is passed through as if it held in every complex direction. `dp_complex_direction_limit` (limit.c:7607) already samples four rays, but only for the `dp_find` shapes. Fix: substitute x = a + r e^{iθ} with θ symbolic, then require uniformity in θ. As a cheap necessary condition, test the four axis rays plus the two diagonals, and decline when they cannot be shown to agree.

#### W3. Series layer: a prefactor that still depends on the variable is multiplied into 0 or ComplexInfinity. As a result Re/Im/Conjugate/Abs-of-exponential and log|oscillation| are treated as constants. (Severity: critical; a large family)
```
Limit[Re[x]/x, x->Infinity]            -> 0                (true: 1; x is real on this approach)
Limit[Exp[Re[x]]/x, x->Infinity]       -> 0                (true: Infinity)
Limit[Conjugate[x]/x, x->Infinity]     -> 0                (true: 1)
Limit[Exp[Re[x]/x], x->Infinity]       -> 1                (true: E)
Limit[Im[x]/x, x->0]                   -> ComplexInfinity  (true: 0)
Limit[Conjugate[z]/z, z->0]            -> ComplexInfinity  (true: 1)
Limit[Re[z]/z, z->0]                   -> ComplexInfinity  (true: 1)
Limit[Abs[2^x]/x, x->Infinity]         -> 0                (true: Infinity; Abs[2^x] evaluates to 2^Re[x])
Limit[Abs[2^n]^(1/n), n->Infinity]     -> 1                (true: 2)
Limit[Abs[E^n]^(1/n), n->Infinity]     -> 1                (true: E)
Limit[Abs[(-2)^x]^(1/x), x->Infinity]  -> 1                (true: 2)
Limit[Abs[Exp[x^2]]^(1/x), x->Infinity]-> 1                (true: Infinity)
Limit[Abs[Exp[-x^2]]^(1/x), x->Infinity]-> 1               (true: 0)
Limit[Abs[x!]^(1/x)/x, x->Infinity]    -> 0                (true: 1/E; mpmath gives 0.367882 at x=10^6)
Limit[Log[Abs[Sin[x]]]/x, x->Infinity] -> 0                (true: no limit; near x = k pi the quotient is unbounded below, -2.197 at k=1000 with offset e^{-x^2/1000})
Limit[Abs[Sin[x]]^(1/x), x->Infinity]  -> 1                (true: no limit; it is 0 at every x = k pi)
```
Mechanism: `Series[t Re[1/t], {t,0,2}]` returns `Re[1/t] * SeriesData[t,0,{1},1,3,1]`. `read_leading_term_limit` (limit.c:1503) splits off the non-SeriesData factor as `prefactor`. For a positive leading exponent it sets `result = 0`. At `apply_prefactor:` (limit.c:1750-1755) it then computes `prefactor * result`. Arithmetic folds `Re[1/t]*0` to 0 and `Conjugate[x]*ComplexInfinity` to ComplexInfinity. The guard against coefficients that mention x (limit.c:1622) checks `leading_coef` but never `prefactor`, except in one sub-branch (limit.c:1645).

Fix:
- (a) At `apply_prefactor`, and before any 0/oo shortcut, return NULL when `expr_contains(prefactor, ctx->x)`.
- (b) In a real-direction limit (a real point or ±Infinity, real direction), preprocess Re[x] -> x, Im[x] -> 0, Conjugate[x] -> x, and Abs[b^g] -> Abs[b]^g, where x is the limit variable. That turns most of these into easy limits.
- (c) Series should refuse, or return unevaluated, when a non-analytic head such as Re, Im, Conjugate, Abs, Arg, Floor or Sign wraps the expansion variable, instead of pulling it out as a coefficient.

#### W4. Known defect `Limit[Abs[x^n/n]^(1/n), n->Infinity] = 1` is confirmed and extends to *numeric* bases. (Severity: critical)
```
Limit[Abs[x^n/n]^(1/n), n->Infinity]     -> 1   (true: Abs[x])     [known]
Limit[Abs[2^n/n]^(1/n), n->Infinity]     -> 1   (true: 2; mpmath: 1.99997 at n=10^6)
Limit[Abs[(1/3)^n/n]^(1/n), n->Infinity] -> 1   (true: 1/3)
Limit[Abs[2^n/n]^(2/n), n->Infinity]     -> 1   (true: 4)
Limit[Abs[x^n]^(1/n), n->Infinity]       -> 1   (true: Abs[x])
Limit[Abs[x^n/n^2]^(1/n), n->Infinity]   -> 1   (true: Abs[x])
Limit[Abs[3 x^n]^(1/n), n->Infinity]     -> 1   (true: Abs[x])
Limit[Abs[x^(2n)/n]^(1/n), n->Infinity]  -> 1   (true: x^2 for real x, |x|^2 in general)
Limit[Abs[x^n] n^(1/n)... ]              -> 1   (true: Abs[x])
```
The non-Abs form is right: `Limit[(2^n/n)^(1/n), n->Infinity] = 2`. Restricting the cascade shows the answer comes from `Method->"Substitution"` (and also `"Asymptotic"`), which answers 1 for `Abs[2^n/n]^(1/n)`. The likely mechanism: a substitution at Infinity folds `Abs[...]^(1/Infinity)` = `Abs[...]^0` to 1, the ∞^0 trap. At a numeric point, `has_divergent_exponent_at` (limit.c, used in `try_numeric_point_substitution`) guards this. No equivalent guard covers the infinite point when the base is an `Abs` (or `2^Re[n]`, per W3) whose growth is not recognised. Fix: reject any substitution or termwise evaluation where a Power's exponent tends to 0 and its base tends to 0 or ∞, or cannot be shown to stay bounded away from both. Route those shapes to `layer5_log_reduction`, and make sure the Abs is first rewritten as in W3(b) (Abs[g]^h = Exp[h Log[Abs[g]]] with Log|g| = Re Log g).

#### W5. Related: `(x^n)^(1/n)` gives x. (Severity: high)
`Limit[(x^n)^(1/n), n->Infinity]` returns `x`; the true value is `Abs[x]`. For real n, (x^n)^(1/n) = exp((1/n)(n ln|x| + i·Arg(e^{i n Arg x}))) -> |x|, because the wrapped argument is bounded by π. mpmath with x = -2 at n = 10^6 + 0.3 gives 2.0 + 1.9e-6 i. The answer x is wrong for every x off the positive real axis. Also `(x^n/n)^(1/n) -> x` (true: Abs[x]). `Method->"Gruntz"` and `"Asymptotic"` both return x. They apply the "valid for x > 0" rule (x^n)^(1/n) = x without a positivity check.

#### W6. Multivariate limits use the polar radial limit at fixed angle as a proof. (Severity: high)
```
Limit[x^2 y/(x^4+y^2), {x,y}->{0,0}]           -> 0   (true: Indeterminate; 1/2 on y = x^2)
Limit[x y^2/(x^2+y^4), {x,y}->{0,0}]           -> 0   (1/2 on x = y^2)
Limit[x^2 y^2/(x^2 y^2+(x-y)^2), {x,y}->{0,0}] -> 0   (1 on y = x)
Limit[x^4 y^4/(x^2+y^4)^3, {x,y}->{0,0}]       -> 0   (1/8 on x = y^2)
Limit[x^3 y/(x^6+y^2), {x,y}->{0,0}]           -> 0   (1/2 on y = x^3)
Limit[x^2 y^3/(x^4+y^6), {x,y}->{0,0}]         -> 0   (1/2 on x = y^(3/2))
Limit[x y^3/(x^2+y^6), {x,y}->{0,0}]           -> 0   (1/2 on x = y^3)
```
The reference CAS gives Indeterminate on the first three, and mpmath gives 0.5 on the curves at t = 10^-3 and 10^-6. Root cause: `resolve_angular_limit` (limit.c:7188-7197) takes an "angle-free constant -> the limit". The radial limit at each fixed θ only proves convergence along straight lines, not uniform convergence. Fix: accept the polar value only together with a θ-uniform bound, |f - L| <= g(r) with g -> 0 and g free of θ (for example from magnitude bounds on the polar form with |cos|, |sin| <= 1). Otherwise also test the monomial curves y = c·x^(p/q) taken from the Newton polygon of numerator and denominator. Decline when neither settles it. Separately, `Limit[(x^2-y^2)/(x-y), {x,y}->{1,1}]` stays unevaluated (a gap: the true value is 2).

#### W7. L'Hospital returns an Interval when the derivative ratio has no limit. (Severity: high)
```
Limit[x/(x+Sin[x]), x->Infinity]            -> Interval[{1/2, Infinity}]   (true: 1; mpmath 0.99999966 at 10^6)
Limit[(x+Sin[x])/(x-Sin[x]), x->Infinity]   -> Interval[{0, Infinity}]     (true: 1)
Limit[(x^2+Sin[x])/(x^2+Cos[x]), x->Infinity] -> Interval[{2/3, 2}]        (true: 1)  [Method "Asymptotic"]
```
The reference CAS gives 1 for the first and third. Root cause: `layer5_lhospital` (limit.c:2197) takes the derivative ratio as soon as the substituted n'/d' is not 0/0 or ∞/∞ (limit.c:2231-2235). Here that is `1/(1+Cos[Infinity]) = 1/(1+Interval[{-1,1}])`. L'Hospital's rule is only a sufficient condition: when f'/g' has no limit, nothing follows. Fix: in the L'Hospital loop and in any substitute-at-Infinity layer, reject a result containing `Interval`, or any oscillatory head evaluated at an infinity. The true limits fall to the bounded-squeeze argument (x + Sin x = x(1 + O(1/x))).

#### W8. The squeeze bound for negative powers is a *lower* bound, and unbounded poles are missed. (Severity: high)
```
Limit[1/(x Sin[x] + 1/x), x->Infinity]           -> 0   (true: no limit; equals x at x = k pi)
Limit[x/(x^2 Sin[x]^2 + 1), x->Infinity]         -> 0   (equals x at k pi)
Limit[1/(x^2 Sin[x] + x), x->Infinity]           -> 0   (real poles where Sin x = -1/x)
Limit[Exp[-x]/(Sin[x]^2 + Exp[-2x]), x->Infinity]-> 0   (equals e^x at k pi: 2.4e1364 at k=1000)
```
Root cause: `magnitude_upper_bound` (limit.c:641), in the Power branch at limit.c:700-706. For a negative integer exponent it returns `bound(base)^n`. That is an upper bound on |base| raised to a negative power, so it is a lower bound on |base^n|. The comment there says "keep Abs wrap", but the code does not. Fix: for n < 0, return `Abs[base]^n` unless a positive *lower* bound on |base| is available.

#### W9. Gruntz treats Tan/Sec/Csc/Cot (and, through other layers, Gamma at negative infinity and 1/Sin) of a divergent argument as tractable. (Severity: high)
```
Limit[Exp[-x] Sec[x], x->Infinity]   -> 0   (true: Indeterminate; -1.3e137 at the pole offset e^{-2x}, k=100)
Limit[Exp[-x] Tan[x], x->Infinity]   -> 0
Limit[Exp[-x] Cot[x], x->Infinity]   -> 0
Limit[Exp[-x] Csc[x], x->Infinity]   -> 0
Limit[Exp[-x]/Sin[x], x->Infinity]   -> 0
Limit[Exp[-x]/(1+Sin[x]), x->Infinity] -> 0
Limit[x Exp[-x]/Cos[x], x->Infinity] -> 0
Limit[Exp[-x] Tan[x]^2, x->Infinity] -> 0
Limit[Gamma[-x] Exp[-x^2], x->Infinity] -> 0  (poles at every positive integer)
```
The reference CAS gives Indeterminate for `Exp[-x] Sec[x]`. Root cause: in `gruntz.c:650-674`, the `SAFE` whitelist (Sin, Cos, **Tan, Cot, Sec, Csc**, ArcSin, ...) is accepted with no check that the argument tends to a finite point where the function is analytic. Its own comment says this is "only sound for functions that are TRACTABLE at the limit of their argument". Fix: accept a SAFE head only when the limit of its argument is finite and the head is analytic there. Otherwise GZFAIL. (Sin and Cos with a divergent argument may be kept only as globally bounded factors, never as series coefficients.)

#### W10. `Exp[x](Sin[x]+1)/x` is given a definite value by two different methods, and the two disagree. (Severity: high)
`Limit[Exp[x] (Sin[x]+1)/x, x->Infinity]` returns `Infinity` under Automatic. `Method->"Bounded"` returns **0** and `"Asymptotic"` returns Infinity. True: no limit. The expression is exactly 0 at x = 3π/2 + 2kπ and unbounded elsewhere. The suspects are the Bounded group and the Asymptotic termwise product rule, which treats `1+Sin[x]` as bounded away from 0.

#### W11. Rational functions at `ComplexInfinity` are called Indeterminate. (Severity: medium)
```
Limit[(x^2+1)/(2x^2+3), x->ComplexInfinity] -> Indeterminate   (true: 1/2)
Limit[x^3/(x^2+1), x->ComplexInfinity]      -> Indeterminate   (true: ComplexInfinity)
```
The reference CAS gives 1/2. There is no dedicated handling of a ComplexInfinity point. Fix: substitute x -> 1/w and take w -> 0 with Direction -> Complexes (once W2 is fixed).

#### W12. One-sided limit through a branch-cut crossing of ArcTan returns the principal value on both sides. (Severity: medium)
```
Limit[ArcTan[2 I + x], x->0, Direction->"FromBelow"] -> I ArcTanh[2] = 1.5708 + 0.5493 I
    (true: -Pi + I ArcTanh[2] = -1.5708 + 0.5493 I; Mathilda's own N[ArcTan[2 I - 10^-8]] = -1.5708 + 0.549306 I)
```
`has_real_jump_at` (limit.c:1269) knows about ArcCot, ArcCoth, Arg and two-argument ArcTan. It does not know about ArcTan, ArcTanh, ArcSin, ArcCos and ArcSinh, whose cuts sit off the real axis and are crossed when a *complex constant + x* moves along the real direction. Fix: extend the cut table, or test Im(arg) and Re(arg) against each head's cut set.

#### W13. `Limit[ArcTan[x], x->I]` gives a malformed result and leaks messages. (Severity: low to medium)
The output is `Pi/4 + I*Infinity + (I/2)*Log[2]`, preceded by 6x `Less::nord` / `Greater::nord` messages. The true value is `DirectedInfinity[I]` (ArcTan ≈ (i/2)(log 2 - log|t|) ± π/4). A finite term is added to an infinity and never absorbed, and an internal comparison emits unsuppressed messages. Those messages flip an enclosing `Check[]`.

#### W14. `DiracDelta` one-sided. (Severity: low)
`Limit[DiracDelta[x], x->0, Direction->"FromAbove"]` returns `DiracDelta[0]`; the true value is 0 (the reference CAS gives 0). Numeric-point substitution returns the unevaluated value at the point. Treat DiracDelta, Floor and friends as non-continuous in `try_numeric_point_substitution`.

### HANG / performance

- **H1.** `Limit[(1+x)^(10^6)/(1+10^6 x), x->0]` hits TIMEOUT at 20 s. The value is trivially 1 by continuity. With `10^5` it takes 3.2 s. The cause is the `Together` inside `try_numeric_point_substitution` / `try_continuous_substitution` (limit.c:1308-1405), which expands huge powers. Fix: substitute directly first when the denominator does not vanish at the point, before calling Together.
- **H2.** `Limit[(1+x)^10000/x, x->Infinity]` takes 11.9 s, and `(1+x)^100000/x` runs over 60 s. The leading-term or degree reasoning is trivial here; the time goes into Series or Together on an expanded polynomial.
- **H3.** One unreproduced run timed out: `Limit[Exp[-1/x^2], x->0, Direction->I]` hit the outer 30 s `timeout` once during a batch, even though `TimeConstrained[..., 20]` was inside. It then ran 12 times in 0.43 s. It is possibly load-related; it is flagged only because TimeConstrained did not fire.

### GAPs (missing capability; not wrong)

- **Discontinuous heads, two-sided and at non-jump points (largest gap; 34 of 52 probes unevaluated).** These stay unevaluated: `Floor/Ceiling/Round/Sign/UnitStep/HeavisideTheta/FractionalPart/IntegerPart/Mod/Boole/KroneckerDelta` at a jump (should be Indeterminate). So do continuous compositions: `Floor[x^2]` at 0 -> 0, `Floor[-x^2]` at 0 -> -1, `Sign[x^2]` -> 1, `x^2 Sign[x]` -> 0, `Floor[Cos[x]]` at 0 -> 0, `Floor[Sin[x]]` at Pi/2 -> 0, `Floor[1/x]` at Infinity -> 0, `Ceiling[1/x]` at Infinity -> 1, `Floor[x]-x` at Infinity -> Interval[{-1,0}]. **Piecewise fails even one-sided**: `Limit[Piecewise[{{1,x<0}},2], x->0, Direction->"FromAbove"]` stays unevaluated (true: 2), and the continuous `Piecewise[{{x,x<0}},x^2]` at 0 stays unevaluated (true: 0). Only the one-sided Floor/Sign/UnitStep/FractionalPart probes work.
- `Direction -> Complexes` given as a string, and complex directions not on the imaginary axis (1-I).
- Oscillation envelopes the reference CAS returns: `Exp[Sin[x]]` -> Interval[{1/E,E}], `x(1+Sin[x])` -> Interval[{0,oo}], `Sin[x+1/x]-Sin[x]` -> 0, `Sin[Sqrt[x+1]]-Sin[Sqrt[x]]` -> 0, `Sec[x]/x` -> Indeterminate, `(2+Sin[x])^(1/x)` -> 1, `(x+Sin[x])^(1/x)` -> 1, `Sin[x]/Floor[x]` -> 0, `x^2 Sin[1/x]/Sin[x]` at 0 -> 0, `Tanh[1/x]` two-sided -> Indeterminate.
- Special functions: `LogIntegral[x] Log[x]/x` -> 1, `ProductLog[x]/Log[x]` -> 1, `EllipticK[m]+Log[1-m]/2` at 1- -> 2 Log 2, `StruveH[0,x]-BesselY[0,x]` -> 0, `Erf[x]^Exp[x^2]` -> 1, `Erfi[x] Exp[-x^2] x` -> 1/Sqrt[Pi], `Sqrt[x] BesselJ[0,x]` and `x BesselJ[0,x]` at oo, `ArcSec[x]/Sqrt[x-1]` at 1+ -> Sqrt[2], `ProductLog[-1,x]` at 0- -> -oo, `ProductLog` at -oo.
- Gruntz-class: `(Log[E^x-x]-x) E^x/x` -> -1.
- Symbolic derivative limits: `(f[x]-f[0])/x` -> f'[0], `(f[x+h]-f[x])/h` -> f'[x].
- `DiscreteLimit` is not implemented (`DiscreteLimit[(-1)^n, n->Infinity]` stays unevaluated). The `Assumptions -> Element[n, Integers]` form does work (`Sin[Pi n]` -> 0).
- Parameters: `Exp[a x]/Exp[b x]` with a > b -> oo, `Exp[a^2 x]` with a real, and `1/x^(1/3)` at 0- -> DirectedInfinity[-(-1)^(2/3)] all stay unevaluated. `x Exp[-x] ArcSin[x]` is fine.
- `Limit[ConditionalExpression[...]]` and `Limit[x == ..]` stay unevaluated. `Limit[Sin[x]/x, "x"->0]` returns `Sin[x]/x` silently, with no `Limit::ivar`.
- Cosmetic: `Binomial[2n,n] Sqrt[n]/4^n` is returned as `E^(-1+(2-Log[2])/2) Sqrt[2 Pi]/Pi`, which is correct but not simplified to 1/Sqrt[Pi]. `Cos[x]/(2+Sin[x])` at oo gives the loose envelope Interval[{-1,1}]; the true range is ±1/Sqrt[3].

### Convention notes (not counted as wrong)

- The default two-sided limit gives `ComplexInfinity` for an odd real pole (`Limit[1/x,x->0]`, `Sin[x]/x^2`). The reference CAS defaults to Reals and gives Indeterminate; Mathilda gives Indeterminate only under `Direction->Reals`. Similarly `Limit[x^(-2/3), x->0]` returns Infinity, while the reference gives Indeterminate because the left side approaches along the direction (-1)^(-2/3). Document this, or align the default with Reals.
- `Limit[1/x, x->0, Assumptions->x>0]` ignores the assumption on the limit variable and gives ComplexInfinity rather than Infinity.

---

## Category summary

| Category | Probes | Pass | Wrong | Gap/other | Notes |
|---|---:|---:|---:|---:|---|
| A Algebraic / rational / radicals / one-sided basics | 40 | 37 | 0 | 3 | convention only (A02, A40), A28 gap |
| B Trig at 0 and Infinity, inverse trig | 50 | 42 | 2 | 6 | W7 (B47, B48) |
| C Gruntz / nested exp-log at Infinity (classic suite) | 48 | 47 | 0 | 1 | all 16 Gruntz-thesis cases right |
| D Discontinuous heads (Floor, Sign, Piecewise, ...) | 52 | 17 | 1 | 34 | largest gap; W14 |
| F Parameters + Assumptions | 50 | 47 | 0 | 3 | strong |
| G Special functions (Gamma, Stirling, Ei, Bessel, Zeta, ...) | 52 | 47 | 0 | 5 | strong |
| H Branch cuts, complex points/directions, ComplexInfinity | 73 | 50 | 14 | 9 | W1, W3, W11, W12, W13 |
| K Complex Direction (I, -I, Complexes) | 20 | 11 | 9 | 0 | W1, W2 |
| I Sequences, n -> Infinity, Abs^(1/n) family | 58 | 31 | 21 | 6 | W3, W4, W5 |
| R Re/Im/Conjugate/Abs of the variable | 26 | 18 | 6 | 2 | W3 |
| J Multivariate / iterated | 30 | 22 | 7 | 1 | W6 |
| L Misc (unknown f, lists, inexact, Root points) | 40 | 36 | 0 | 4 | |
| O Oscillation at Infinity / 0 | 40 | 31 | 3 | 6 | W7, W9, W3 |
| P + s2 Bounded-squeeze / poles accumulating at Infinity | 27 | 7 | 13 | 7 | W8, W9, W10 |
| S Stress / deep cancellation / towers | 30 | 26 | 0 | 4 | all deep cancellations right |
| T Parameter sign decides the answer | 36 | 35 | 0 | 1 | |
| V Inverse/hyperbolic at cuts, essential singularities | 36 | 32 | 0 | 4 | |
| X Malformed input / options / huge exponents | 30 | 27 | 1 | 2 | W11, H1 |
| **Total** | **~738** | **~563 (76%)** | **~77** | **~98** | no crashes, 0 leaks |

### Strengths observed

The real-direction analytic core is very solid:
- Every classical Gruntz case is right.
- Deep series cancellations are right (`Tan[Sin]-Sin[Tan]`, Arnold's limit, order-13 Sin).
- Stirling and Gamma-ratio limits, Ei/Ci/Si constants, and one-sided Abs/Sign/Floor are right.
- Parametric exponentials with assumptions, and the iterated-limit order, are right.

The wrong answers cluster in five places:
1. Complex directions (W1, W2).
2. Non-analytic heads of the variable reaching Series as "constants" (W3, W4, W5).
3. Polar sampling taken as proof (W6).
4. Oscillation or poles at infinity handled by L'Hospital, Gruntz or the squeeze with no validity check (W7 to W10).
5. ComplexInfinity points (W11).
