# Adversarial review of `Product` (Mathilda, binary as of v0.7547, 2026-12-29)

Scope: symbolic `Product`: finite (numeric and symbolic bounds), indefinite, infinite, bilateral, multiple, step, options;
the convergence gate (`src/sum/sum_converge.c` `product_convergence`); the engines in `src/product/*.c`.
I made no repository edits. Probe scripts and harness are in this directory (`h.m` harness; `f1.m f2.m f3.m m1.m m2.m m3.m i1.m … i7.m`).

**How truth was established.** Finite products with symbolic bounds were checked by the harness `fin[]`: the closed form
at n = n0..n1 against the same `Product` enumerated at the concrete bound, compared at 30 digits. Infinite products were
checked against mpmath (`nprod` or partial products at 25–50 digits) and closed forms derived by hand. Every value
finding below has a numeric confirmation. wolframscript was used only as a hint, and it agrees with every truth stated here.

About 620 probes ran. Known baseline UNEVAL records in `tests/sum_product_oracle/baseline.txt` (k²+1, k²+k+1,
hyperfact-2, gamma-2, cantor-fin, viete-fin, iprod-cantor, iprod-k-3, iprod-alt-pairs) are not reported again as new.
Probes in the same families that the corpus does not cover are listed under GAP.

---

## Ranked findings

### WRONG (soundness)

#### W1. Euler product returns `Zeta[s]` for complex `s` with Re s ≤ 0, where the product tends to 0 or diverges
```
Product[1/(1 - Prime[k]^(1 - I)), {k, 1, Infinity}]      (* s = -1+I *)
  -> Zeta[-1 + I]  = 0.01688 - 0.11416 I     (plus a leaked Greater::nord message)
Product[1/(1 - Prime[k]^(1/2 - I)), {k,1,Infinity}]  -> Zeta[-1/2+I]   (s = -1/2+I)
Product[1/(1 - Prime[k]^(2 - 3 I)), {k,1,Infinity}]  -> Zeta[-2+3I]
Product[1/(1 - Prime[k]^(-I)), {k,1,Infinity}]       -> Zeta[I]         (s = I)
Product[1/(1 - Prime[k]^(-2 I)), {k,1,Infinity}]     -> Zeta[2I]
```
**Truth.** For Re s = σ < 0 each factor has |1/(1 − p^{−s})| ≈ p^{σ} → 0, so the partial products tend to **0**.
The reference convention is 0, or at least not ζ(s). For σ = 0, |p^{−s}| = 1, so the factors never tend to 1 and the
product **diverges**. Confirmed with mpmath over the first 17,984 primes (p < 2·10^5). For s = −1+I the partial product
after 10 / 100 / 1000 / 10000 primes is 5e-12 / 4e-223 / 2e-3397 / 1e-45342. For s = I the partial products swing between
1e-1584 and 1e+113. The reference CAS leaves all of these unevaluated.
**Root cause.** `src/product/product_eulerprime.c:115-124`. The divergence guard evaluates `s > 1` and rejects only on a
literal `False`. For complex `s`, `Greater` is unordered: it emits `Greater::nord`, stays unevaluated and is not `False`,
so the Zeta template is accepted.
**Fix.** Test `Re[s] > 1` (Re s = 1, s ≠ 1 can be allowed, since the product converges conditionally there by the PNT),
and accept only on a literal `True`. Evaluate it under `Quiet`, or use `Re` directly, so the `nord` message no longer
fires.

#### W2. Lower bound `-Infinity` (one-sided or bilateral) returns `Indeterminate` for convergent products
| input | Mathilda | truth |
|---|---|---|
| `Product[1 - 1/k^2, {k, -Infinity, -2}]` | Indeterminate | 1/2 |
| `Product[1 - 4/k^2, {k, -Infinity, -3}]` | Indeterminate | 1/6 |
| `Product[1 - x^2/k^2, {k, -Infinity, -1}]` | Indeterminate | Sin[πx]/(πx) |
| `Product[1 - 1/(4 (2k+1)^2), {k, -Infinity, Infinity}]` | Indeterminate | 1/2 = cos²(π/4) |
| `Product[1 - 1/(9 (k+1/2)^2), {k, -Infinity, Infinity}]` | Indeterminate | 1/4 = cos²(π/3) |
| `Product[1 - x^2/(k+1/2)^2, {k, -Infinity, Infinity}]` | Indeterminate | Cos[πx]² |
| `Product[1 - 1/(2k+1)^2, {k, -Infinity, Infinity}]` | Indeterminate | 0 (k = 0 factor is 0) |
| `Product[1 - 1/(4(k+1/2)^2), {k, -Infinity, Infinity}]` | Indeterminate | 0 (k = 0, −1 factors are 0) |
| `Product[2^k, {k, -Infinity, 0}]` | Indeterminate (+ Sum::div) | 0 (factors → 0) |

Derivation: reflect k → −k, which turns each case into the k ≥ 1 product Mathilda already evaluates correctly; for
example Π_{k≤−2}(1−1/k²) = Π_{j≥2}(1−1/j²) = 1/2. Bilateral sums are split at 0 the same way, using Π_{k≥0}(1−x²/(2k+1)²) = cos(πx/2).
The reference gives 1/2 for rows 1 and 4.
**Root cause.** `src/product/product.c:740-790`. The infinite-range convergence gate runs only when
`s.imax == Infinity` (line 754), and nothing handles `s.imin == -Infinity`, so the range reaches `dispatch_def`
unchanged. `Product\`Telescoping` checks only `imax == Infinity` (`product_telescoping.c:176`) and then forms
`g(imax+1)/g(imin)` with `imin = -Infinity` (`:264`), giving `0·∞` or `1^∞`, which is `Indeterminate`. The rational
stages do the same.
**Fix.** In `product_spec_scoped`, rewrite `{k, -Infinity, b}` to `{k, -b, Infinity}` with body `f(-k)`. For
`{k, -Infinity, Infinity}`, use `Product[f(k), {k,0,∞}] * Product[f(-k), {k,1,∞}]`, each through the gate. Also make the
stages decline on a non-finite `imin`.

#### W3. `Product\`BesselZero` applies the Hadamard product outside its validity region (ν ≤ −1)
```
Product[1 - x^2/BesselJZero[-1, k]^2, {k,1,Infinity}]   -> ComplexInfinity    truth 2 BesselJ[1,x]/x
Product[1 - x^2/BesselJZero[-2, k]^2, {k,1,Infinity}]   -> ComplexInfinity    truth 8 BesselJ[2,x]/x^2
Product[1 - 1/BesselJZero[-3/2, k]^2, {k,1,Infinity}]   -> -Sqrt[Pi/2] BesselJ[-3/2,1] = 1.381773   truth 0.815294
Product[1 - x^2/BesselJZero[nu, k]^2, {k,1,Infinity}]   -> Gamma[1+nu](2/x)^nu BesselJ[nu,x]  (no condition)
```
**Truth.** For integer ν = −n, J_{−n} = (−1)^n J_n, so the positive zeros are j_{n,k}. The product is therefore
Γ(n+1)(2/x)^n J_n(x), which is finite. The emitted Γ(ν+1) has a pole at negative integers. Check at x = 1, ν = −1: the
partial product over the zeros of J_1 gives 0.88013, against 2J_1(1) = 0.88010 (difference is the tail approximation).
For −2 < ν < −1, x^{−ν}J_ν(x) has a pair of purely imaginary zeros ±iy₀, which are not counted by `BesselJZero`
(the positive real zeros). For ν = −3/2, y₀ solves tanh y = 1/y, y₀ = 1.199679. The correct product is the claimed
formula divided by (1 + x²/y₀²): 1.381773/(1+1/1.43923) = 0.815294. mpmath partial product over 4000 zeros of
x sin x + cos x, with tail correction: 0.815294.
**Root cause.** `src/product/product_besselzero.c:62-130`. The gate checks only `imin == 1` and that ν is free of k;
nothing requires ν > −1.
**Fix.** Require ν > −1 (provable). Map a negative integer ν to |ν|. Otherwise decline.

#### W4. Infinite q-product emitted with no `|q| < 1` check, so divergent products get a `QPochhammer` value
```
Product[1 - (3/5 + 4 I/5)^k, {k, 1, Infinity}]   -> QPochhammer[3/5 + 4I/5, 3/5 + 4I/5]
Product[1 + (4/5 + 3 I/5)^k, {k, 1, Infinity}]   -> QPochhammer[-4/5 - 3I/5, 4/5 + 3I/5]
Product[1 - q^k, {k, 1, Infinity}] /. q -> E^I     (the same, via symbolic q)
Product[1 - x^k, {k, 1, Infinity}, Assumptions -> x > 1]   -> QPochhammer[x, x]
```
**Truth.** With |q| = 1 and q not a root of unity, q^k is dense on the unit circle, so the factors 1 − q^k do not tend to
1 and the product **diverges**. The reference gives `Product::div` for the first input. Under x > 1 the factors tend to
−∞, which also diverges. The explicit numeric case `Product[1 - (3/2)^k, …]` already gives `Product::div` correctly.
**Root cause.** `src/product/product_qproduct.c:260-297` (`try_qproduct_infinite`). The precondition `|qbase^b| < 1` is
stated in the comment at `:131` but never checked. The gate in `product.c:756` returns UNKNOWN for |q| = 1 and does not
read `Assumptions`.
**Fix.** Emit only when `Abs[qbase^b] < 1` is provable: numerically, or from the Assumptions/`$Assumptions`. For a
symbolic q the generic answer is acceptable (the reference does it too), but a provable |q| ≥ 1 should give
`Product::div`.

#### W5. Correct infinite products fire `Check[]`: internal-probe messages leak from the convergence gate
```
Check[Product[(1 + 1/k) E^(-1/k), {k,1,Infinity}], "F"]     -> "F"   (answer is E^-EulerGamma)
Check[Product[E^((-1)^k/k), {k,1,Infinity}], "F"]          -> "F"   (answer 1/2)
Check[Product[1/(1 - Prime[k]^(-2 - I)), {k,1,Infinity}], "F"] -> "F"
Check[Product[k Sin[1/k], {k,1,Infinity}], "F"]           -> "F"   (held product, still fires)
```
The leaked messages are `Power::infy` (×3 plus `General::stop`), `Sum::div`, `Greater::nord` and `Infinity::indet`.
They appear on about 25 of my infinite probes, among them I30, I31, I16, J36, J37, K39, P-series, L26 and D11.
Under the project rules a message that reaches `Check[]` selects the wrong branch, so the answer is wrong.
**Root cause.** With `VerifyConvergence -> False` the messages disappear, so the source is the gate:
`product_convergence` in `src/sum/sum_converge.c:747-800`, through `sc_limit` / `sc_product_tail` / the Sum
convergence probe. These internal probes are not muted. `Greater::nord` comes from W1's `s > 1` test.
**Fix.** Run the gate's Limit/Sum probes under the internal-probe mute (`g_arith_warnings_muted` /
`mth_message_gated`), which is invisible to both `Quiet` and `Check`.

#### W6. `Product[E^(I/k), {k,1,Infinity}]` gives `Indeterminate` (and leaks `Sum::div`)
**Truth.** The partial products are e^{iH_n}: unit modulus, with an argument that goes to ∞, so there is no limit.
The answer should be held with `Product::div`, as for `Product[1 + I/k, …]`. The cause is `Product\`LogSum`
(`product_logsum.c`), which exponentiates a divergent `Sum` (E^(I·∞)). That stage should decline when its Sum
diverges.

#### W7. Wrong `Product::div` verdicts (message only; the product stays held)
* `Product[1 - 1/k + I/k, {k,1,Infinity}]` gives `Product::div`. But |1 − 1/k + i/k|² = 1 − 2/k + 2/k², so the modulus
  tends to 0 like n^{−1} and the product **tends to 0**. Under Mathilda's own policy (`product.c:747-750`: a product
  tending to 0 IS 0) the answer is 0.
* `Product[(k + a)/(k + b), {k,1,Infinity}, Assumptions -> a < b]` gives `Product::div`. For real a < b the partial
  products are ~ n^{a−b}, which tends to 0, so the answer is 0. `Assumptions` is ignored and the message says "does not
  converge". The same message appears for generic a, b and for `(k+a)(k+b)/((k+c)(k+d))`, which converges whenever
  a+b = c+d.

### HANG

#### H1. `NProduct` / `N[...]` of a divergent product does not terminate
```
NProduct[(1 + 1/k^2)^(k^2), {k, 1, Infinity}]      (* still running after 60 s; TimeConstrained fired *)
N[Product[(1 + 1/k^2)^(k^2), {k, 1, Infinity}]]    (* same, because N falls back to NProduct *)
```
The factors tend to e, so the product diverges; `Product` itself answers `Product::div` in under 1 ms. `NProduct` should
run the same term test (`product_term_test`) before it starts extrapolating.

### GAP (capability a strong CAS has; ranked by value)

1. **Numeric-base q-products are not recognised.** Symbolic q works and `/. q -> 1/2` gives `QPochhammer[1/2,1/2]`, but
   the literal forms stay unevaluated: `Product[1 - 1/2^k, {k,1,∞}]` (reference: `QPochhammer[1/2,1/2]`),
   `1 + 1/2^k`, `1 + 1/3^k` (k ≥ 0), `1 - 2/3^k`, `1 - E^(-k)`, `1 - 2/2^k` from 2, `1 + 1/(2^k-1)`, the finite
   `Product[1 - 2^(-k), {k,1,n}]`, and `Product[1 - (1/3)^k, {k,m,n}]`. `(1/2)^k` auto-normalises to `2^-k`, which the
   affine q-matcher (`qinf_affine`) does not read as q^k.
2. **A zero factor inside an infinite range is not detected when the gate returns DIV/UNKNOWN.** Each of these is 0:
   `Product[1 + (-1)^k/k, {k,1,∞}]`, `Product[1 - 1/k^3, {k,1,∞}]` (the reference gives 0), `1 + (-1)^k/k^2` from 1,
   `1 + (-1)^(2^k)` from 0, `1 + I^(2^k)`, `1 - 2/2^k` from 1, `1 - (1/2)^k` from 0. Also `QPochhammer[1, q]` and
   `QPochhammer[-1, -1]` are returned instead of 0 (`Product[1 - (-1)^k, …]`, `Product[1 + (-1)^k, …]`).
   Fix: scan for an integer root of the factor at or after imin before running any stage.
3. **Euler products other than `1/(1-p^-s)`.** `1 - Prime[k]^-2` (6/π²; the reference does it), `1 + p^-2` (15/π²),
   `(1+p^-2)/(1-p^-2)` (5/2), `(p²-1)/(p²+1)` (2/5), `1 - p^-3`, `1/(1+p^-2)`, and `1 - 1/p` (→ 0). Inverting the
   template (body = 1/(Zeta factor)) and allowing products of templates would close most of these.
4. **Non-unit step with a symbolic or infinite upper bound** is held: `Product[k, {k,1,n,2}]` (the reference has a
   Floor/Gamma form), `{k, n, 1, -1}`, `Product[1 - 1/k^2, {k,2,∞,2}]` (= 2/π), `{k,3,∞,2}` (= π/4),
   `Product[1 - 1/(2k+1)^2, {k,1,∞,2}]`, `Product[1 - q^k, {k,1,∞,2}]`. Substituting k = s·j + imin is enough.
5. **Finite products with irreducible polynomial bodies**, beyond the known k²+1 / k²+k+1: `k^2+2`, `k^2-2`,
   `k^2+a^2`, `k^3+1`, `k^4-1`, `(k^3-1)/(k^3+1)`, `(k^2+1)/k^2`, `Product[k^2+1, {k,-n,n}]`. The factored input
   `(k+I)(k-I)` already works, so factoring over the splitting field (Root/Pochhammer) is all that is missing.
6. **Power-of-k bodies:** `k^a` (= n!^a), `Sqrt[k]`, `k^n`, `Sqrt[-k]`, `Sqrt[k^2]`, `(-k)^k`, `((k+1)/k)^a`,
   `(k+1)^k/k^k`, `(k+1)^(-k)`, `k^(2k)`, `k^(k^2)`. Multiple products that need these are held as well:
   `Product[i j, {i,1,n},{j,1,n}]` (= n!^{2n}) and `Product[j, {i,1,n},{j,1,i}]` (BarnesG).
7. **Gamma/Factorial bodies:** `k!` (BarnesG[n+2]), `Gamma[k+1/2]`, `Binomial[n,k]`, `(2k)!/(k!)^2`,
   `(k+1)!/k!` (= (n+1)!), `Gamma[k+1]/Gamma[k]`, `Pochhammer[a,k]`.
8. **Finite trig products:** `Sin[kπ/n]` k = 1..n−1 (n/2^{n−1}; the reference does it), `Sin[kπ/(2n)]`,
   `Cos[kπ/(2n+1)]` (2^{−n}), `Tan[kπ/(2n+1)]`, `2Cos[2^k x]` (sin(2^n x)/sin x), finite Cantor `1 - x^(2^k)`,
   `1 + x^(3^k)`, `1 + x^(2^k) + x^(2^(k+1))`, and `x - E^(2πik/n)` (= xⁿ − 1).
9. **Infinite closed forms not reached:** `1 + 1/k^4` ((cosh √2π − cos √2π)/(2π²)), `1 - x^4/k^4`, `(k^4-1)/(k^4+1)`,
   alternating rationals (`1 + (-1)^(k+1)/k` = 1, `(1+1/k)^((-1)^k)` = 2/π, `1 - (-1)^k/k^2` from 2 = cosh(π/2)/π,
   `(1+(-1)^k/k)^2` = 1), `(1+1/k)^(k+1/2)/E` = e/√(2π), `(1+1/k)^I E^(-I/k)` = e^{−iγ}, the telescoping
   `k^(1/k)/(k+1)^(1/(k+1))` = 1, `1 + 1/k^2` from n, `Cos[x/2^k]^2`, `Cosh[x/2^k]`, `(1+Cos[x/2^k])/2`,
   `Cos[I/2^k]`, Cantor `(1/2)^(3·2^k)` (base not normalised), `1 - (1/3)^(2^k)`, `Product[1 - 1/BesselJZero[0,k]^2, {k,2,∞}]`
   (imin = 1 only), and bilateral closed forms such as `(k^2+2)/(k^2+1)` over ℤ (= sinh²(√2π)/sinh²π) and
   `k^2/(k^2+1)` from −∞ to −1.
10. **Finite q-products:** `1 - q^(2k)`, `1 - q^(2k-1)`, `1 - q^(k+2)`, `1 - q^(k-3)` (all of them are
    `QPochhammer[…, q^b, n]`), and the q-telescoping `(1-q^(k+1))/(1-q^k)` = (1−q^{n+1})/(1−q). The infinite versions
    of the first two work, so the finite stage lacks the affine q^{bk+c} reading.
11. **Indefinite:** `1 - q^k`, `k^k`, `k^2+1`, `Cos[x/2^k]`, `E^(1/k)` (the definite version works: `E^HarmonicNumber`).
12. **Minor:**
    * `Product[{k, k^2}, {k,1,n}]` stays held (list bodies are not threaded).
    * An unknown option `Product[k, {k,1,3}, Foo -> 1]` is silently accepted.
    * `Product[k, {1,2,3}]` stays held with no `itraw` message.
    * `Product[1 - 1/(k+a)^2, {k,1,∞}]` returns the unsimplified `E^(2+2a-2(1+a)) Gamma[1+a]^2/(Gamma[a]Gamma[2+a])`
      instead of a/(1+a).
    * The closed form for `n^k` (k = 1..n) is `n^(n(n+1)/2)`, which gives 0^0 = Indeterminate at n = 0 where the empty
      product is 1.
    * Telescoped rationals over `{k, m, n}` give 0/0 at small integer bounds, e.g. `(k-2)/(k+2)` at m = n = 1 (truth −1/3).
      These are removable singularities, not wrong numbers.

---

## Category table (approximate counts; "pass" = correct value, or held where no closed form is expected)

| # | Category | probes | pass | WRONG | HANG | GAP |
|---|---|---|---|---|---|---|
| A | Finite, rational/hypergeometric bodies, symbolic bounds (incl. negative and two-symbol bounds, poles/zeros in range) | ~115 | ~96 (83%) | 0 | 0 | ~17 (+2 removable 0/0) |
| B | Finite, exponential/geometric/sign/complex bodies (`(-1)^k`, `I^k`, `x^(k^2)`, `E^(1/k)`, …) | ~45 | ~40 (89%) | 0 | 0 | ~5 |
| C | Finite special: trig, Cantor/Viète, Gamma/Factorial, power-of-k, finite q-products | ~50 | ~15 (30%) | 0 | 0 | ~35 |
| D | Infinite rational (Gamma/sinh/cos closed forms, telescoping, zeros/poles in range) | ~80 | ~70 (88%) | 0 | 0 | ~10 |
| E | Infinite convergence verdicts (0 vs div vs convergent; alternating, oscillatory, complex) | ~55 | ~50 (91%) | 3 (W6, W7×2) | 0 | — |
| F | Infinite exp/log-sum bodies (`E^(1/k^2)`, `k^(1/k^2)`, `(-2)^(1/k^2)`, Weierstrass) | ~35 | ~27 (77%) | 0 (values) | 0 | ~8 |
| G | Infinite q-products (symbolic/numeric/complex q, \|q\| = 1, Assumptions) | ~55 | ~35 (64%) | 4 (W4) | 0 | ~16 |
| H | Euler products over primes | ~30 | ~9 (30%) | 5 (W1) | 0 | ~16 |
| I | Viète / Cantor / Bessel-zero infinite engines | ~40 | ~23 (58%) | 3 (W3) | 0 | ~14 |
| J | Lower bound −∞, one-sided and bilateral | ~28 | ~6 (21%) | 10 (W2) | 0 | ~12 |
| K | Iterator forms, steps, multiple, options, indefinite, N/NProduct, messages | ~90 | ~70 (78%) | W5 (Check fires on ~25 correct infinite answers) | 1 (H1) | ~18 |

Memory: `leaks --atExit` on a script of 12 representative symbolic/infinite products reported **0 leaks**.
Performance is good: every symbolic probe ran in under 1 s except one (D19, 4.7 s, held). `Product[k, {k,1,20000}]`
takes 0.9 ms; `Product[1 - 1/k^2, {k,2,200000}]` takes 0.1 ms (closed form); the machine-float `{k,2,10^6}` case takes 16 ms.

## Suggested priority
1. W1 (one-line guard fix in `product_eulerprime.c:116`) and W2 (reflect −∞ bounds in `product.c`). These are the two
   that return wrong numbers to plain input.
2. W3 (ν > −1 gate) and W4 (|q| < 1 gate plus Assumptions).
3. W5 (mute the gate's internal probes). It affects many correct answers under `Check`.
4. H1, then GAP items 1–4, which are cheap: q-base normalisation, a zero-factor scan, Euler-template inversion, and
   step substitution.
