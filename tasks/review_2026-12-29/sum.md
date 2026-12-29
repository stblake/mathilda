# Adversarial review of `Sum` (Mathilda)

**Target.** `./Mathilda` built at 21:42 on 2026-12-29: HEAD `f8e8dfd39` (v0.7547) plus another
session's uncommitted edits to `src/sum/sum_conv*.c` and `sum_converge.c`. A copy is pinned at
`Mathilda.bin` in this folder and was run with cwd = repo root. The binary was rebuilt once
mid-review, which changed `GenerateConditions` output, so **every result below was re-run on the
pinned copy**.

**Method.** About 650 harnessed probes (`p1.py` … `p7.py`, driven by `harness.py`, 25 s limit per
probe, one process each), plus about 120 ad-hoc probes (`gc.m`, `c*.m`, `b*.m`). Truth comes from:
- closed forms derived by hand, checked against mpmath at 30–40 digits;
- direct partial sums for anything that is a finding;
- finite symbolic sums: the closed form compared with Mathilda's own enumeration at concrete bounds.

mpmath `nsum` turned out to be unreliable on oscillating terms (it was wrong on `Cos[k]^4/k^2`),
so every oscillating finding was checked against an exact Fourier-series formula instead. The
reference CAS was used only as a hint.

The oracle corpus (`tests/sum_product_oracle/`) was read first. Its baselined records are not
repeated here except where this review found a wider failure class (marked *extends S10*, etc.).

---

## Ranked findings

### WRONG (soundness)

**W1. A bilateral sum that no stage closes returns `Indeterminate`, even when it converges.**
```
Sum[(-1)^k/(k^2+1), {k,-Infinity,Infinity}]   -> Indeterminate   (truth Pi Csch[Pi] = 0.27202905498...)
Sum[E^(-k^2), {k,-Infinity,Infinity}]         -> Indeterminate   (truth EllipticTheta[3,0,1/E] = 1.77263720482...)
Sum[Sinc[k], {k,-Infinity,Infinity}]          -> Indeterminate   (truth Pi)
Sum[Sinc[k]^2, {k,-Infinity,Infinity}]        -> Indeterminate   (truth Pi)
Sum[1/(k^2+a^2), {k,-Infinity,Infinity}]      -> Indeterminate   (truth Pi Coth[Pi a]/a)
Sum[x^Abs[k], {k,-Infinity,Infinity}]         -> Indeterminate   (truth (1+x)/(1-x), |x|<1)
Sum[Exp[-0.5 k^2], {k,-Infinity,Infinity}]    -> Indeterminate   (truth 2.50662828804...)
(also with GenerateConditions -> True)
```
- **Numeric check.** mpmath gives `nsum((-1)^k/(k^2+1), [-inf,inf]) = 0.27202905498213316295`, which
  equals `pi/sinh(pi)`. A direct 101-term sum of `e^{-k^2}` gives 1.7726372048266521530.
- **Root cause.** `hg_stage` (`src/sum/sum_hypergeometric.c:928-929`) guards a non-integer lower
  bound with `is_infinity_sym(imin)`, which matches only `+Infinity`. For `-Infinity` (that is,
  `Times[-1, Infinity]`) it substitutes `k -> k - Infinity` and returns `Indeterminate`. This
  happens even for `E^(-k^2)`, which is not hypergeometric at all.
- **Why the safeguard misses it.** `sum.c:1201-1205` keeps that `Indeterminate` whenever
  `sum_bilateral_split` fails, and the split fails whenever one half has no closed form.
- **Fix.** In `hg_stage`, reject `-Infinity` too. In `sum.c`, replace an `Indeterminate` that the
  split could not repair with `NULL` (hold the sum), unless a pole on the lattice is the reason.

**W2. The geometric stage loses all precision with a machine base: wrong values, then
`ComplexInfinity`/`Indeterminate`.**
```
Sum[0.99^k k^5,  {k,0,Infinity}] -> 1.16322596442948*^14  (truth PolyLog[-5,.99] = 1.16439*^14, 0.1% off)
Sum[0.99^k k^6,  {k,0,Infinity}] -> ComplexInfinity      (truth 6.9513390601370100*^16)
Sum[0.99^k k^10, {k,0,Infinity}] -> Indeterminate        (truth 3.4338135433584687807*^28)
Sum[0.9^k k^9,   {k,0,Infinity}] -> 2.2606581854*^15     (truth 2.1527032076910900*^15, 5% off)
Sum[0.9^k k^10,  {k,0,Infinity}] -> Indeterminate
```
- **Numeric check.** A 40,000-term partial sum of `0.99^k k^10` gives `34338135433584687806991770100.0`,
  matching `polylog(-10, 0.99)`.
- **Correct path for comparison.** The exact base `(99/100)^k` gives the right answer, and so does
  substituting `x -> 0.99` into the symbolic result.
- **Root cause.** `Sum\`Geometric` (`src/sum/sum_geometric.c`) builds the closed form with machine
  coefficients, the finite-sum-minus-limit route with large alternating terms. Cancellation
  destroys it for degree ≳ 5 and a base near 1.
- **Fix.** For an inexact base, solve with a symbolic or rationalised base and substitute at the
  end. Alternatively use the Eulerian-polynomial form `x A_d(x)/(1-x)^{d+1}`, which has no
  cancellation for `0 < x < 1`. Or decline and let the compiled numeric loop sum the series.

**W3. The `Coth` closed form for `Sum[1/(k^2+ε)]` cancels catastrophically when ε is a machine number.**
```
Sum[1/(k^2 + 10.^-8),  {k,1,Infinity}] -> 1.6449340667357149   (truth 1.6449340560249942)
Sum[1/(k^2 + 10.^-12), {k,1,Infinity}] -> 1.644906433284632    (truth 1.6449340668471441)
Sum[1/(k^2 + 10.^-20), {k,1,Infinity}] -> -5551.115123125783   (truth 1.6449340668482264)
```
- **Truth.** `zeta(2) - ε zeta(4) + ...`, confirmed with mpmath `nsum` at 40 digits.
- **Root cause.** `sum_rational.c:263-281` builds `(Pi β Coth[Pi β] - 1)/(2β²)` with a machine `β`.
  The infinite path does not apply the `internal_contains_inexact` decline that `sr_finite` has
  (`sum_rational.c:785`).
  - `Sum\`Hypergeometric` on the same input gives the right 1.644934066847144.
  - The minus sign is unaffected (`1/(k^2 - 10.^-12)` is correct), because it goes through `Cot`.
- **Fix.** Decline inexact summands in the infinite rational stage as well. Alternatively,
  rationalise, solve exactly, and evaluate `N` at the input precision with guard digits.

**W4. `GenerateConditions -> True` with an `Assumptions` that makes the series divergent returns
the divergent closed form with no condition.**
```
Sum[x^k, {k,0,Infinity}, GenerateConditions->True, Assumptions->x>1]    -> 1/(1-x)
Sum[k x^k, {k,0,Infinity}, GenerateConditions->True, Assumptions->x>1]  -> x/(1-x)^2
Sum[x^k/k, {k,1,Infinity}, GenerateConditions->True, Assumptions->x<-1] -> -Log[1-x]
Sum[Exp[a k], {k,0,Infinity}, GenerateConditions->True, Assumptions->a>0] -> 1/(1-E^a)
```
- **Truth.** Each series diverges: the terms do not tend to 0.
- **Root cause.** `sum.c:1239-1244` (`sum_generate_conditions`) treats a condition that simplified
  to `False` the same as `True`, and returns `r` unconditioned.
- **Fix.** On `False`, emit `Sum::div` and hold the sum, as the `True` branch of
  `GenerateConditions` already does for a numeric divergent series.

**W5. `Assumptions` is ignored on the closed-form path (extends corpus record `div-assumed-x`,
S10, beyond geometric `x>1`).**
```
Sum[x^k,{k,0,Infinity},Assumptions->x< -1]            -> 1/(1-x)
Sum[x^k/k,{k,1,Infinity},Assumptions->x< -1]          -> -Log[1-x]
Sum[Binomial[n,k],{k,0,Infinity},Assumptions->n< -1]  -> 2^n          (diverges: |C(n,k)| ~ k^{-n-1}/|Γ(-n)|)
Sum[Exp[a k],{k,0,Infinity},Assumptions->a>0]         -> 1/(1-E^a)
Sum[1/k^s,{k,1,Infinity},Assumptions->s<1]            -> ConditionalExpression[Zeta[s], Re[s]>1]   (the condition contradicts the assumption)
```
- **Fix direction.** Run `sum_conv_condition(f, var, as)` whenever `Assumptions` is given, not
  only under `GenerateConditions`. Hold the sum with `Sum::div` when the condition is `False`.

**W6. `GenerateConditions` on a multiple sum drops the outer variable's condition and repeats the
inner one.**
```
Sum[x^i y^j, {i,0,Infinity}, {j,0,Infinity}, GenerateConditions->True]
 -> ConditionalExpression[1/((1-x)(1-y)), Abs[y] < 1 && Abs[y] < 1 && Abs[y] < 1]
```
- **Truth.** `Abs[x] < 1 && Abs[y] < 1`. With `x = 2`, `y = 1/2` the returned condition holds but
  the series diverges.
- **Root cause.** `sum.c:1352` calls `sum_generate_conditions(r, f, a[1], …)` once, with the first
  spec only. Meanwhile each inner `Sum` produces its own `ConditionalExpression` for `j`, and those
  get And-ed in repeatedly through the `ConditionalExpression` merge (`sum.c:1245-1256`).
- **Fix.** Generate the condition for each spec against the summand at that level. Deduplicate
  with `sum_conv_canonical`.

**W7. The hypergeometric stage's first term `Binomial[0, j]` is identically 0 for integer `j`,
which makes the closed form 0 or `Indeterminate`.**
```
Sum[Binomial[k,j] x^k, {k,0,Infinity}]       -> (j Binomial[0,j] LerchPhi[x/(x-1),1,-j])/(x-1)
   at j=2, x=1/2 -> 0                        (truth x^j/(1-x)^(j+1) = 2; nsum confirms 2.0)
Sum[Binomial[n,k] Binomial[k,j], {k,0,n}]    -> Binomial[0,j] HypergeometricPFQ[{-n,1},{1-j},-1]
   at j=2, n=5 -> Indeterminate              (truth Binomial[n,j] 2^(n-j) = 80)
```
- **What works.** Starting at `k = j` gives the right answer: `2^(n-j) Binomial[n,j]`. The
  reference CAS returns the same broken form for the second sum, so it is a known trap.
- **Root cause.** `hg_stage` (`sum_hypergeometric.c:950-975`) skips leading terms that are
  *numerically* zero, but not a leading term that vanishes for every integer value of a symbolic
  parameter (`Binomial[0,j]`, `1/Gamma[-j]`, …).
- **Fix.** When `t(lo)` contains a parameter-dependent `Binomial`/`1/Gamma` that is zero for integer
  parameters, decline. Alternatively start the series at the parameter's natural start (`k = j`),
  as the symbolic-lower-bound branch already does.

**W8. `Sum\`Tail` adds a spurious `0^(-1-m)` term to the hockey-stick identity.**
```
Sum[Binomial[k,m], {k,m,n}] -> 0^(-1-m) + Binomial[1+n, 1+m]      (truth Binomial[n+1, m+1])
   at m=3, n=6 -> ComplexInfinity  (truth 35)
```
- **Root cause.** `hg_tail_stage` (`sum_hypergeometric.c:1106`). The subtracted tail's first term,
  read at a symbolic start, leaves `0^(-1-m)`, which is `ComplexInfinity` for every `m > -1`.
- **Fix.** Verify the Tail result numerically at two or three integer parameter values before
  accepting it. Reject any result that contains `0^(expr)` with a symbolic exponent.

**W9. A Kronecker delta encoded as `0^(n-2)` makes small `n` `Indeterminate` (related to S4).**
```
Sum[Binomial[n,k] Binomial[k,2] (-1)^k, {k,0,n}] -> (0^(n-2) (n-1) n)/2
   n = 0, 1, 2 give Indeterminate  (truth 0, 0, 1)
Sum[Binomial[n,k] Binomial[k,m] (-1)^k, {k,0,n}] -> Sin[m Pi]/((m-n) Pi)
   at m=2 this is 0 for every n, but the truth at n = 2 is 1
```
- **Truth.** `(-1)^m δ_{nm}`. The second form is correct only as a limit.
- **Fix.** Emit `KroneckerDelta[n, m]` (or a `Piecewise`), never `0^(n-m)` or `Sin[mπ]/(m-n)`.

**W10. A Hurwitz closed form with a parameter shift hides a pole; `GenerateConditions` does not
flag it.**
```
Sum[1/(k+a)^2, {k,0,Infinity}] -> Zeta[2,a];  /. a->-2  -> 5/4 + Pi^2/6
Sum[1/(k+a)^2, {k,0,Infinity}, GenerateConditions->True] -> Zeta[2, a]   (no condition)
```
- **Truth at `a = -2`.** The term at `k = 2` is `1/0`, so the sum is infinite.
- **Context.** `Zeta[s, -2]` uses the convention that drops the zero terms. For symbolic `s`,
  `Re[a] > 0` *is* generated, so the integer-`s` route is inconsistent.
- **Fix.** Add `!(a ∈ ℤ ∧ a ≤ 0)` in `sum_hurwitz.c` and the convergence-condition generator.

**W11. `GenerateConditions` drops the condition for a lower bound of `-Infinity`.**
```
Sum[x^k, {k,-Infinity,0}, GenerateConditions->True] -> 1/(1 - 1/x);  /. x->1/2 -> -1   (divergent)
```
- **Truth condition.** `Abs[x] > 1`.
- **Root cause.** `sum.c:1219-1225` returns `r` untouched when `imin` is infinite.
- **Fix.** Reflect `k -> -k`, as `sum_one_spec` already does at `sum.c:1158`, and generate the
  condition for the reflected spec.

**W12 (minor, edge value `n = 0`).**
- `Sum[(-1)^k Binomial[2n,k], {k,0,n}] -> (-1)^n Binomial[2n,n]/2`. This is 1/2 at `n = 0`; the
  truth is 1. Equivalently `(-1)^n Binomial[2n-1,n]`, which is right at `n = 0`.
- `Sum[k Binomial[n,k]^2, {k,0,n}] -> n^2 (2n-1)!/n!^2` is `Indeterminate` at `n = 0`.
- Prefer forms that are regular at the boundary (`n Binomial[2n-1, n-1]`).

### HANG

**H1. Rational sums whose denominator has degree ≥ 5 with non-cyclotomic roots run longer than
120 s.** The corpus only records `1/(k^7+3)`.
```
Sum[1/(k^5+2), {k,0,Infinity}]                      > 120 s
Sum[1/(k^9+2), {k,0,Infinity}]                      > 120 s
Sum[(k^3+2k+7)/(k^6+3k^2+11), {k,1,Infinity}]       > 120 s
Sum[1/(k^6+k+1), {k,0,Infinity}]                    > 120 s (killed)
```
- **Comparison.** `1/(k^3+2)`, `1/(k^4+2)` and `1/(k^5+1)` finish in under 1 s.
- **Suspected cause.** Radical root extraction and simplification of `(-2)^{1/5}·ζ_5^j` in
  `Sum\`Rational`.
- **Fix.** Use a time budget and fall back to a `RootSum[den, PolyGamma…]` form instead of
  explicit radicals.

**H2. `N[Sum[…]]` on a held, slowly convergent series takes more than 60 s.** Example:
`N[Sum[4^k/(k^2 Binomial[2k,k]), {k,1,Infinity}], 30]`, whose terms decay like `k^{-3/2}`.
This is NSum territory, but it is reached by plain `N` of a `Sum` this review saw held (gap G-hyp).

### LEAK

**L1. `Sum\`Hypergeometric` leaks about 7.5 MB (13,400 objects) on one call.**
- **Trigger.** `Sum[Binomial[n,k] Binomial[k,j], {k,0,n}]`; isolated with
  `leaks --atExit -- Mathilda.bin -file ll5.m`.
- **Where.** The root leaks are allocated in `flint_mpoly_mat_rref` (`flint_bridge.c:10261/10265`,
  realloc'd through `tc_flint_reallocate`) and in `ss_rec` (`modular.c:453`, 83 expression trees).
- **Comparison.** `Sum\`Zeilberger` and `Sum\`Gosper` on the same input leak nothing.
- **Suspected cause.** A FLINT `rref` under a `TimeConstrained`/abort unwinds without freeing.
  This matches the memory note on evaluator-free kernels needing `abort_protect_push`.

### Robustness (no wrong value)

- `Sum[(-1)^k k! E^k/k^k, {k,1,Infinity}]` and `Sum[(-1)^k k^k/(k! E^k), …]` emit
  `$RecursionLimit::reclim` before the correct verdict (`Sum::div` for the first, held for the
  second). Something in the convergence gate is recursing.
- `Method -> "Bogus"` stays unevaluated silently, with no `Sum::method`-style message.
- `GenerateConditions -> True` combined with a strict method (`Method -> "Geometric"`) holds a sum
  that the same method closes without `GenerateConditions`.

### GAP (missing capability, ranked by how basic it is)

1. **No linearity.** `Sum` does not split a `Plus` summand whose pieces fall into different
   families, or into the same family with different bases.
   - Unevaluated: `Sum[2^k+3^k, {k,0,n}]`, `Sum[k+2^k, {k,0,n}]`, `Sum[1/2^k+1/3^k, {k,0,Infinity}]`,
     `Sum[(2^k+3^k)/5^k, {k,0,Infinity}]`, `Sum[1/k^2+(-1)^k/k^2, …]`, `Sum[(1+(-1)^k)/k^2, …]`,
     `Sum[x^k+y^k, …]`.
   - `Sum[1/k^2+1/k^3]` works only because both pieces go through the same stage.
   - **Fix.** Add a linearity stage. For an infinite range, split only when every piece converges;
     otherwise a convergent sum would be split into divergent parts.
2. **Bilateral sums.** These need two-sided closed forms (theta functions, `Csch`), not just the
   fix in W1.
3. **Symbolic `a²` in quadratic denominators.** `Sum[1/(k^2+a^2), {k,1,Infinity}]` is unevaluated,
   although `1/(k^2-a^2)` closes. `k/(k^4+a^4)` is also unevaluated.
4. **Trig × geometric.** `Sum[r^k Cos[k t]]`, `Sum[(1/2)^k Cos[k]]` and `Sum[r^k Sin[k t]/k]` are
   unevaluated.
5. **Trig × `(-1)^k`, trig × rational.**
   - `Sum[(-1)^k Sin[k]/k]` (truth −1/2) and `Sum[(-1)^k Cos[k]/k]` are unevaluated.
   - So are `Sum[Sin[k]/(k(k+1))]` and `Sum[Cos[k]/(k^2+4)]`.
6. **Euler sums with shifts, weights or alternation.** All unevaluated:
   - `HarmonicNumber[k]/(k+1)^2` (ζ(3));
   - `HarmonicNumber[k]/(k(k+1))` (ζ(2));
   - `HarmonicNumber[k] x^k`, `HarmonicNumber[k]/2^k`, `HarmonicNumber[k] x^k/k`;
   - `(-1)^k HarmonicNumber[k]/k` and `(-1)^k HarmonicNumber[k]/k^2`;
   - `HarmonicNumber[2k]/k^2`;
   - `(HarmonicNumber[k]-Log[k]-EulerGamma)/k`.
7. **Log–zeta family.** Unevaluated: `Log[k]^2/k^2` (ζ''(2)), `Log[k]/k^(3/2)`, `Log[k]/k^s`,
   `(-1)^k Log[k]/k^2`, `(-1)^k Log[k]/k`.
   - LogRational misses `(-1)^k Log[1+1/k]` (`-Log[Pi/2]`) and `Log[1+1/k^3]`.
8. **Dirichlet eta.** `(-1)^k/k^s` (symbolic, or machine `s = 0.5`) is unevaluated, including
   under `GenerateConditions`. Corpus G2.
9. **Steps other than 1, and reversed iterators.** All unevaluated (corpus G4):
   - `{k,0,n,2}`, `{k,2,Infinity,2}`, `{k,0,Infinity,2}` with `1/k!`;
   - `{k,1,Infinity,3}`, `{k,1,Infinity,1/2}`;
   - `{k,Infinity,1,-1}`.
10. **Finite trig, harmonic and Fibonacci sums; Lambert series.** Corpus G6/G7. Additionally
    unevaluated:
    - `Sum[Cos[2kx], {k,0,n}]`, `Sum[k Cos[kx], {k,1,n}]`, `Sum[Fibonacci[2k], {k,0,n}]`;
    - `Sum[ArcTan[1/(2k^2)], {k,1,n}]`, `Sum[1/(Sqrt[k]+Sqrt[k+1])]`;
    - `Sum[1/(2^k-1)]`, `Sum[x^k/(1-x^k)]`.
11. **Indefinite sums.** Unevaluated: `Sum[1/k,k]` (`HarmonicNumber[k-1]`), `Sum[1/k^2,k]`,
    `Sum[Log[k],k]` (`LogGamma[k]`), `Sum[Sin[k],k]`, `Sum[Cos[2k+1],k]`, `Sum[Binomial[7,k],k]`,
    `Sum[HarmonicNumber[k],k]`.
12. **Symbolic bounds.**
    - Unevaluated: `Sum[1/k^3,{k,m,Infinity}]`, `Sum[(-1)^k/k,{k,m,Infinity}]`,
      `Sum[1/(k^2-1),{k,m,Infinity}]`, `Sum[1/k^2,{k,n+1,Infinity}]`, `Sum[1/k^2,{k,m,n}]`,
      `Sum[1/k,{k,n,2n}]`.
    - `Sum[f[k],{k,a,a+2}]` is not expanded.
    - `Sum[Binomial[n,k],{k,0,m}]` stays held. That is right: it has no closed form.
13. **Double sums.** Unevaluated: `1/(i j (i+j))` (2ζ(3)), `1/(i^2 j^2)` with `j ≥ i`,
    `1/(i+j)!`, `(-1)^(i+j)/(i^2 j^2)`, `Min[i,j]`, and dependent geometric inner sums.
14. **Other families.** Unevaluated:
    - `Sum[4^k/(k^2 Binomial[2k,k])]` (π²/2);
    - `Sum[Binomial[2k,k]/(k 4^k)]` (2 Log 2);
    - `(-1)^k Binomial[2k,k]/(4^k(k+1))`;
    - `KroneckerSymbol[k,3]/k`, `(-1)^Floor[k/3]/k^2`, `(-1)^k MoebiusMu[k]/k^2`;
    - `(Zeta[k]-1)/k`, `Zeta[2k]/4^k`;
    - `Sum[Binomial[n,3k]]`, `Sum[1/Binomial[n,k]]`, `Sum[Binomial[n-k,k]]` (Fibonacci).
15. **Presentation, not wrong.**
    - `Sum[1/(k(k+1)),{k,m,Infinity}] -> Gamma[2+m]/(m(1+m)Gamma[1+m])`, which is just `1/m`.
    - `Sum[(-1)^k Binomial[n,k],{k,0,m}]` keeps an `n` in the denominator.
    - `(-1)^(k+1)/(k^3 Binomial[2k,k])` is left as a `4F3` instead of `2ζ(3)/5`.
    - `Sum[1/k,{k,1,10^7}]` is `EulerGamma + PolyGamma[0, 10^7+1]`, while `10^6` gives a Rational.

---

## Category table

Totals are harnessed probes plus manual judgement for the INFO-only groups. "Pass" means correct,
or correctly held, or correctly `Sum::div`. My own reference slips (5 records), and the
half-integer lattice convention of `{k,1/2,n}`, are counted as pass.

| Category | Probes | Pass | Wrong | Hang | Unevaluated (gap) |
|---|---|---|---|---|---|
| Divergence traps: must be held or `Sum::div` (incl. bilateral and poles) | 45 | 45 | 0 | 0 | 0 |
| Convergent series that must not get `Sum::div` (false-positive check) | 40 | 40 | 0 | 0 | 36 held (no false `div`) |
| Subtle convergence (oscillating, periodic, `I^k`, `(-1)^(k^2)`) | 50 | 43 | 0 | 0 | 6 |
| Poles inside the range | 25 | 24 | 1 (W10) | 0 | 1 |
| Infinite values: classical | 85 | 62 | 5 (W1) | 0 | 18 |
| Bilateral (subset of the above plus ad hoc) | 16 | 8 | 7 (W1) | 0 | 1 |
| Machine precision | 30 | 23 | 3 (W2, W3) | 0 | 4 |
| Parameters and special values | 20 | 17 | 0 | 0 | 3 |
| Bounds and off-by-one (incl. steps, reversed) | 28 | 21 | 0 | 0 | 7 |
| Symbolic lower bound | 8 | 5 | 0 | 0 | 3 |
| Finite symbolic: polynomial, geometric, alternating, rational | 34 | 34 | 0 | 0 | 2 |
| Finite symbolic: Gosper, hypergeometric, Zeilberger, shifted binomials | 67 | 58 | 5 (W7, W8, W9, W12) | 0 | 7 |
| Finite: trig, harmonic, steps, other | 14 | 0 | 0 | 0 | 14 |
| Multiple sums (finite and infinite) | 21 | 12 | 1 (W6) | 0 | 9 |
| Indefinite | 20 | 13 | 0 | 0 | 7 |
| Engines: Euler, LogZeta, LogRational, ZetaSeries, Dirichlet, Periodic, Trig, Hypergeometric | 80 | 52 | 0 | 0 | 28 |
| `GenerateConditions` (`p3` plus `gc.m`) | 74 | 61 | 6 (W4, W6, W10, W11, bilateral) | 0 | 7 |
| `Assumptions` | 13 | 5 | 6 (W5) | 0 | 1 |
| `Method` / `VerifyConvergence` | 15 | 13 | 0 | 0 | 2 (silent bad method, GC with a strict method) |
| Performance / hang | 34 | 28 | 0 | 6 (H1, H2) | 0 |
| Leaks (`leaks --atExit`, 12 statements) | 12 | 11 | 1 (L1) | — | — |

**Strong areas.**
- The divergence gate never accepted an analytic continuation: `2^k`, `(-1)^k k`, `1/k^(1+1/k)`,
  `Binomial[2k,k]/4^k`, `Sin[k]^2/k`, `1/(i^2+j^2)` and `1/(k+1/2)` bilateral are all held with
  `Sum::div`.
- It never put `Sum::div` on a convergent series.
- Poles on the lattice are handled.
- Classical closed forms, Zeilberger, Dirichlet series and trig Fourier series (including
  `Cos[7k]/k^2` outside `[0, 2π]`) are correct.

**Where the wrong answers cluster.**
1. The bilateral route (W1).
2. Machine numbers fed to exact closed forms (W2, W3).
3. Conditions and assumptions (W4–W6, W10, W11).
4. Symbolic-parameter starting terms in the hypergeometric and Tail stages (W7, W8, W9).

## Files
- Harness: `harness.py`. Probe sets: `p1.py`–`p7.py`. Raw results: `p*.out` and `p*.json`.
  Scripts: `gc.m`, `c.m`, `b*.m`, `ll5.m` (leak repro).
- Pinned binary: `Mathilda.bin`. Run it with cwd `/Users/user/Mathilda_dev/Mathilda`.

All paths are under `/private/tmp/claude-501/s/438067011849/scratchpad/review_sum/`.
