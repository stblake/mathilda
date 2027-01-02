# Series

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Series[f, {x, x0, n}]`**

generates a power-series expansion of f about x = x0 up to order (x - x0)^n.

**`Series[f, x -> x0]`**

generates the leading term of a power-series expansion of f about x = x0.

**`Series[f, {x, x0, nx}, {y, y0, ny}, ...]`**

iteratively expands f, first in x, then in y, etc.

**`Series[f, {x, Infinity, n}]`**

expands around x = Infinity by substituting x -\> 1/u.

<details>
<summary>Notes</summary>

Series handles Taylor, Laurent (negative powers), and Puiseux (fractional powers) expansions, as well as logarithmic and symbolic-exponent cases such as x^x and (1+x)^n. The Assumptions -\> assm option (also read from an ambient Assuming\[...\] scope or $Assumptions) uses the sign/reality/domain of parameters and the expansion variable to simplify coefficients (Sqrt\[a^2\] -\> a, Abs\[a\] -\> a, Log\[a^p\] -\> p Log\[a\] for a \> 0), pick the Log branch of the integral family at x = 0, and expand non-analytic heads (Abs\[x\], Sign\[x\], UnitStep\[x\], Conjugate\[x\]). The result of Series is a SeriesData object; use Normal to convert it back to an ordinary expression by dropping the O-term. Series is Protected and does not hold its arguments; the expansion variable must evaluate to a symbol, or the call is left unevaluated with Series::ivar.

</details>

## Examples (23)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (9)

```mathematica
In[1]:= Series[Exp[x], {x, 0, 10}]
Out[1]= 1 + x + 1/2 x^2 + 1/6 x^3 + 1/24 x^4 + 1/120 x^5 + 1/720 x^6 + 1/5040 x^7 + 1/40320 x^8 + 1/362880 x^9 + 1/3628800 x^10 + O[x]^11

In[2]:= Series[f[x], {x, a, 3}]
Out[2]= f[a] + Derivative[1][f][a] (x - a) + 1/2 Derivative[2][f][a] (x - a)^2 + 1/6 Derivative[3][f][a] (x - a)^3 + O[x - a]^4

In[3]:= Series[Cos[x]/x, {x, 0, 10}]
Out[3]= 1/x - 1/2 x + 1/24 x^3 - 1/720 x^5 + 1/40320 x^7 - 1/3628800 x^9 + O[x]^11

In[4]:= Series[Sqrt[Sin[x]], {x, 0, 10}]
Out[4]= Sqrt[x] - 1/12 x^(5/2) + 1/1440 x^(9/2) - 1/24192 x^(13/2) - 67/29030400 x^(17/2) + O[x]^(21/2)

In[5]:= Series[x^x, {x, 0, 4}]
Out[5]= 1 + Log[x] x + 1/2 Log[x]^2 x^2 + 1/6 Log[x]^3 x^3 + 1/24 Log[x]^4 x^4 + O[x]^5

In[6]:= Series[(1 + x)^n, {x, 0, 4}]
Out[6]= 1 + n x + 1/2 (-1 + n) n x^2 + 1/6 (-2 + n) (-1 + n) n x^3 + 1/24 (-3 + n) (-2 + n) (-1 + n) n x^4 + O[x]^5

In[7]:= Series[Sin[1/x], {x, Infinity, 10}]
Out[7]= 1/x - 1/(6 x^3) + 1/(120 x^5) - 1/(5040 x^7) + 1/(362880 x^9) + O[1/x]^11

In[8]:= Series[Sin[x + y], {x, 0, 3}, {y, 0, 3}]
Out[8]= y - 1/6 y^3 + O[y]^4 + (1 - 1/2 y^2 + O[y]^4) x + (-1/2 y + 1/12 y^3 + O[y]^4) x^2 + (-1/6 + 1/12 y^2 + O[y]^4) x^3 + O[x]^4

In[9]:= Series[{Sin[x], Cos[x], Tan[x]}, {x, 0, 5}]
Out[9]= {x - 1/6 x^3 + 1/120 x^5 + O[x]^6, 1 - 1/2 x^2 + 1/24 x^4 + O[x]^6, x + 1/3 x^3 + 2/15 x^5 + O[x]^6}
```

### Worked examples (4)

```mathematica
In[10]:= Series[Erf[x], {x, Infinity, 2}]
Out[10]= 1 + (-1/(Sqrt[Pi] x) + O[1/x]^3)/E^x^2

In[11]:= Series[LogGamma[x], {x, Infinity, 2}]
Out[11]= -x + 1/2 Log[2 Pi] + (-1/2 + x) Log[x] + 1/(12 x) + O[1/x]^3

In[12]:= Series[PolyGamma[0, x], {x, Infinity, 4}]
Out[12]= Log[x] - 1/(2 x) - 1/(12 x^2) + 1/(120 x^4) + O[1/x]^5

In[13]:= Series[PolyGamma[1, x], {x, Infinity, 5}]
Out[13]= 1/x + 1/(2 x^2) + 1/(6 x^3) - 1/(30 x^5) + O[1/x]^6
```

### Applications (10)

A Taylor series, returned as SeriesData with an O-term

```mathematica
In[14]:= Series[Sin[x], {x, 0, 7}]
Out[14]= x - 1/6 x^3 + 1/120 x^5 - 1/5040 x^7 + O[x]^8
```

A Laurent series; the coefficients are Bernoulli numbers over factorials

```mathematica
In[15]:= Series[1/(Exp[x] - 1), {x, 0, 4}]
Out[15]= 1/x - 1/2 + 1/12 x - 1/720 x^3 + O[x]^5
```

A Puiseux series in half-integer powers

```mathematica
In[16]:= Series[Sqrt[Sin[x]], {x, 0, 5}]
Out[16]= Sqrt[x] - 1/12 x^(5/2) + 1/1440 x^(9/2) + O[x]^(11/2)
```

Leading-term form

```mathematica
In[17]:= Series[Sin[x] - x, x -> 0]
Out[17]= -1/6 x^3 + O[x]^5
```

Laurent expansion at the pole, with Stieltjes constants

```mathematica
In[18]:= Series[Zeta[s], {s, 1, 1}]
Out[18]= 1/(s - 1) + EulerGamma - StieltjesGamma[1] (s - 1) + O[s - 1]^2
```

Stirling's expansion, keeping the additive growth head symbolic

```mathematica
In[19]:= Series[LogGamma[x], {x, Infinity, 3}]
Out[19]= -x + 1/2 Log[2 Pi] + (-1/2 + x) Log[x] + 1/(12 x) - 1/(360 x^3) + O[1/x]^4
```

A branch point, with Mathematica's (-1)^Floor[...] sheet discriminator

```mathematica
In[20]:= Series[ArcSin[x], {x, 1, 1}]
Out[20]= 1/2 Pi - (Sqrt[2] Sqrt[1 - x] Sqrt[x - 1])/Sqrt[-1 + x] + O[x - 1]^(3/2)
```

Assumptions simplify Sqrt[a^2] to a in every coefficient

```mathematica
In[21]:= Series[Sqrt[a^2 + x], {x, 0, 2}, Assumptions -> a > 0]
Out[21]= a + x/(2 a) - x^2/(8 a^3) + O[x]^3
```

The sign of the scale selects the -Pi/2 branch

```mathematica
In[22]:= Series[ArcTan[a x], {x, Infinity, 1}, Assumptions -> a < 0]
Out[22]= -1/2 Pi - 1/(a x) + O[1/x]^2
```

Limitation: the pole of Gamma at 0 is not expanded, so the call stays unevaluated

```mathematica
In[23]:= Series[Gamma[x], {x, 0, 1}]
Out[23]= 1/x - EulerGamma + 1/2 (EulerGamma^2 + 1/6 Pi^2) x + O[x]^2
```

## Options & behaviour

**Coefficient arithmetic** automatically promotes to BigInt-backed `Rational` when 64-bit numerators or denominators would overflow, so previously-overflowing Laurent/Puiseux cases like `Series[1/Sin[x]^10, {x, 0, 2}]` and `Series[Sqrt[Log[1 + x]], {x, 0, 12}]` now produce exact coefficients (at the cost of slower evaluation for large orders).

Inverse trigonometric and inverse hyperbolic heads (`ArcSin`, `ArcCos`, `ArcTan`, `ArcCot`, `ArcSinh`, `ArcCosh`, `ArcTanh`, `ArcCoth`) are handled by direct series kernels at `u = 0` rather than by naive repeated differentiation, which would blow up expression size exponentially for higher orders. `ArcCosh` uses the principal-branch identity `ArcCosh[u] = I*ArcCos[u]`, so its expansion at `x = 0` has the expected `I*Pi/2` constant term and imaginary coefficients.

Forward reciprocal heads (`Sec`, `Csc`, `Cot`, `Sech`, `Csch`, `Coth`) are rewritten as `1/Cos[x]`, `1/Sin[x]`, `Cos[x]/Sin[x]`, etc., before expansion. Inverse reciprocal heads (`ArcSec`, `ArcCsc`, `ArcSech`, `ArcCsch`) are rewritten via the identities `ArcSec[z] = ArcCos[1/z]`, `ArcCsc[z] = ArcSin[1/z]`, `ArcSech[z] = ArcCosh[1/z]`, `ArcCsch[z] = ArcSinh[1/z]`, so that a blowing-up inner series (e.g. `z = 1/x`) collapses to a convergent kernel case rather than triggering spurious `Power::infy` warnings.

Expansions where the inner series diverges at the expansion point (e.g. `Series[f[1/x], {x, 0, n}]`) are handled via dedicated at-infinity identities:
- `ArcCoth[1/u] = ArcTanh[u]`, `ArcCot[1/u] = ArcTan[u]` (handled at the series level via inner-series inversion).
- `ArcTan[u] = Pi/2 - ArcTan[1/u]` when the argument blows up (the `+Infinity` real direction). Unlike `ArcCot`/`ArcCsc`/`ArcSec`/`ArcCoth` — whose reciprocal-argument value at the singular point is finite, so the generic `x -> 1/u` Taylor path already handles them — `ArcTan[1/u]` probes `ArcTan[ComplexInfinity]` (Indeterminate) at `u = 0`, so `ArcTan` needs this explicit kernel identity to compose inside `Plus`/`Times` (e.g. `Series[x (Pi/2 - ArcTan[x]), {x, Infinity, n}]`). The bare `Series[ArcTan[x], {x, Infinity, n}]` = `Pi/2 - 1/x + 1/(3 x^3) - 1/(5 x^5) + O[1/x]^(n+1)` is also emitted directly.
- `ArcTanh[1/u] = I*Pi/2 + ArcTanh[u]` (principal branch).
- `ArcSinh[1/v] = -Log[v] + Log[1 + Sqrt[1 + v^2]]` and `ArcCosh[1/v] = -Log[v] + Log[1 + Sqrt[1 - v^2]]` (handled by rewriting at the expression level; the symbolic `-Log[x]` term rides the existing `Log[x]` symbolic-coefficient path).

**Asymptotic expansions at Infinity for special functions with essential singularities**: Some functions have no Laurent series at `Infinity` because their leading behaviour is an essential singularity (a factor like `E^x`). For these the generic `x -> 1/u` substitution would hand a pole to naive Taylor, so they are emitted from dedicated asymptotic identities with the essential factor kept symbolic:
- `Series[ExpIntegralEi[x], {x, Infinity, n}]` returns `E^x (1/x + 1/x^2 + 2/x^3 + ... + O[1/x]^(n+1))`, i.e. `Times[Power[E, x], SeriesData[Power[x, -1], 0, {0!, 1!, ..., (n-1)!}, 1, n+1, 1]]` (DLMF 6.12.2: `Ei(x) ~ E^x Σ_{k≥0} k!/x^(k+1)`). The `E^x` factor rides the expression-level `Times` exactly as a symbolic `x^alpha` prefactor does.
- `Series[Erf[x], {x, Infinity, n}]`, `Series[Erfc[x], ...]`, `Series[Erfi[x], ...]` return the error-function asymptotic expansions (DLMF 7.12.1), each an `Exp[±x^2]` essential-singularity prefactor times a Laurent series in `1/x` with only odd powers populated.  (the leading `1` is the limit); `Erfc = 1 - Erf` uses the negated multiplier without the constant; `Erfi` has all-positive coefficients and a growing `Exp[+x^2]` prefactor. The general coefficient is `a_k = (2k-1)!!/(2^k Sqrt[Pi])` at `x^-(2k+1)`, with alternating signs for `Erf`/`Erfc`.
- `Series[LogGamma[x], {x, Infinity, n}]` returns the Stirling expansion (DLMF 5.11.1): an *additive* growth head `(x - 1/2) Log[x] - x + Log[2 Pi]/2` (kept symbolic, as the `E^x` prefactor is for `ExpIntegralEi`) plus a Bernoulli Laurent tail `Σ_{k≥1} B_{2k}/(2k(2k-1)) x^-(2k-1)` in `1/x`, i.e. `1/(12x) - 1/(360 x^3) + 1/(1260 x^5) - ...`. . (`Gamma[x] = Exp[LogGamma[x]]` still has no series at infinity — it diverges — so `Series[Gamma[x], {x, Infinity, n}]` stays unevaluated.)
- `Series[PolyGamma[m, x], {x, Infinity, n}]` returns the polygamma Stirling expansion (DLMF 5.11.2). The digamma `m = 0` mirrors `LogGamma`: an additive `Log[x]` growth head plus a Laurent tail `-1/(2x) - Σ_{k≥1} B_{2k}/(2k) x^-(2k)`, so . For `m ≥ 1` it is a pure Laurent series in `1/x` with leading power `x^-m` (decays to 0): `PolyGamma[m, x] ~ (-1)^(m-1) [ (m-1)!/x^m + m!/(2 x^(m+1)) + Σ_{k≥1} B_{2k}(2k+m-1)!/(2k)! x^-(2k+m) ]`. E.g. . `PolyGamma[x]` (unindexed) normalises to `PolyGamma[0, x]`. A requested order below the leading power `m` yields a pure `O[1/x]^(n+1)`.
- **Expansion at `-Infinity`** is handled by reflection: `Series[f, {x, -Infinity, n}]` is computed as `Series[f[x -> -x], {x, +Infinity, n}]` and then reflected back `x -> -x`, so the entire `+Infinity` machinery (the special-function asymptotics above and the generic `x -> 1/u` path) is reused verbatim. The result is reported in the canonical `1/x` variable: `Series[Sqrt[x^2 + a x], {x, -Infinity, 1}, Assumptions -> Element[a, Reals]]` = `-x - a/2 + a^2/(8 x) + O[1/x]^2` (the `+Infinity` twin with the odd-exponent terms sign-flipped), and `Series[Sqrt[a^2 x^2 + b x], {x, -Infinity, 1}, Assumptions -> a > 0 && Element[b, Reals]]` = `-a x - b/(2 a) + b^2/(8 a^3 x) + O[1/x]^2`. Because `-Infinity` never reaches the finite-`x0` arithmetic, this path emits none of the spurious `Infinity::indet` warnings the pre-reflection code did.
- **Parametric (scaled) arguments at infinity.** For a head applied to a homogeneous linear argument `c*x` (with `c` free of `x` and its sign known under the assumptions), the sign of `c` selects the branch/direction:
  - *`ArcTan[c x]`* emits `Sign[c] Pi/2 - 1/(c x) + ...`: `Series[ArcTan[a x], {x, Infinity, 1}, Assumptions -> a > 0]` = `Pi/2 - 1/(a x)`, and `-Pi/2 - 1/(a x)` for `a < 0` (the argument runs to `-Infinity`). Composes with the `-Infinity` reflection, so `{x, -Infinity, 1}` flips accordingly.
  - *Saturating heads* `Erf`/`Erfc`/`Tanh`/`FresnelS`/`FresnelC` limit to a sign-dependent constant: `Erf[c x] -> Sign[c]`, `Tanh[c x] -> Sign[c]`, `Erfc[c x] -> 0`/`2`, `FresnelS[c x]`/`FresnelC[c x] -> ±1/2` (at order 0). Emitted directly for the scaled form (the bare `H[x]` emitter, which keeps the exponential/oscillatory tail, is unchanged).
  - *`ArcCosh[c x]`/`ArcSinh[c x]`* take the correct principal branch for `c < 0` via the reflections `ArcCosh[c x] = I Pi + ArcCosh[-c x]` and `ArcSinh[c x] = -ArcSinh[-c x]`: `Series[ArcCosh[a x], {x, Infinity, 1}, Assumptions -> a < 0]` = `I Pi + Log[-2 a x] + ...` (previously the wrong `-I Pi` branch).
  - *Growth/decay heads* `ExpIntegralEi[c x]` and `ExpIntegralE[1, c x]` (`c > 0`) carry the scaled asymptotic: `Series[ExpIntegralEi[a x], {x, Infinity, 1}, Assumptions -> a > 0]` = `E^(a x)/(a x) + O[...]`, and `ExpIntegralE[1, a x]` = `E^(-a x)/(a x) + O[...]`.
- `Series[ExpIntegralE[1, x], {x, Infinity, n}]` returns the first-kind exponential-integral asymptotic (DLMF 6.12.1): `E_1(x) ~ E^(-x) Σ_{k≥0} (-1)^k k!/x^(k+1)` = `E^(-x)(1/x - 1/x^2 + 2/x^3 - ...)`, the decaying `E^(-x)` kept as a symbolic prefactor (mirroring `ExpIntegralEi`).
- `Series[Zeta[x], {x, Infinity, n}]` returns the truncated Dirichlet head `1 + 2^-x + 3^-x + ... + (n+1)^-x`. Because `Zeta[x] = Σ_{k≥1} k^-x` and each `k^-x = Exp[-x Log[k]]` is exponentially smaller than the previous as `x → +∞`, the natural asymptotic scale here is *exponential* (`2^-x`), not a power of `1/x` — so this is a plain `Plus` of powers, not a `SeriesData` with an `O`-term. `n` counts the correction terms kept (bases `2..n+1`); the leading `1` is always present. This is exactly the exp-log form the Gruntz mrv engine consumes to resolve limits like `(Zeta[x] - 1) 2^x → 1` and `Log[Zeta[x] - 1]/x → -Log[2]`.

**Branch phase of a fractional power or Log of a vanishing base** (v0.6162). Near a zero of the base, `s = a0 t^r (1 + u)` with `t = x - x0` and `r = nmin/den`, and `s^alpha = P(t) t^(r alpha) (1 + u)^alpha`, where the phase `P(t) = (a0 t^r)^alpha / t^(r alpha)` is constant on each real half-line but is **not** `a0^alpha` in general. It is kept in the coefficient, as the reference system does: `Series[Sqrt[x^2], {x, 0, 2}]` = `SeriesData[x, 0, {Sqrt[x^2]/x, 0}, 1, 3, 1]`, `Series[Sqrt[x^2 + x^3], {x, 0, 2}]` = `(Sqrt[x^2]/x) x + (Sqrt[x^2]/(2 x)) x^2 + O[x]^3`, `Series[Sqrt[-x], {x, 0, 1}]` = `(Sqrt[-x]/Sqrt[x]) Sqrt[x] + ...`. Likewise the constant `Log[a0 t^r]` of `Log[s]` is no longer split as `Log[a0] + r Log[t]`: `Series[Log[x^2], {x, 0, 2}]` = `Log[x^2] + O[x]^3`, `Series[Log[-x], ...]` = `Log[-x] + ...` (they were `2 Log[x]` and `I Pi + Log[x]`, both wrong for `x < 0`). The splits that are exact still happen: a positive factor of `a0` comes out (`Sqrt[2 x + x^2]` = `Sqrt[2] Sqrt[x] + ...`, `Log[2 x]` = `Log[2] + Log[x] + ...`), and for `-1 < r <= 1` with no residual sign the phase is `1` (`Sqrt[x]`, `Sqrt[Sin[x]]`, `Log[Sqrt[x]] = Log[x]/2`). When the side of `x0` is known the phase is its value at `t = +-1`: at `+Infinity` (`t = 1/x > 0`) and under `Assumptions -> x > x0` it is `a0^alpha` / `Log[a0] + r Log[t]`, the old coefficient; under `x < x0`, e.g. `Series[Sqrt[x^2 + x^3], {x, 0, 2}, Assumptions -> x < 0]` = `-x - x^2/2 + O[x]^3`, `Series[Log[x^2] - 2 Log[x], {x, 0, 2}, Assumptions -> x < 0]` = `-2 I Pi + O[x]^3`.

**Half-Pi constants of ArcTan / ArcCot / ArcTanh / ArcCoth at a pole or zero of the argument** (v0.6162). `ArcTan[1/v]` = `ArcCot[v]` = `(Pi/2) v Sqrt[v^-2] - ArcTan[v]`, and `ArcTanh[1/v]` = `ArcCoth[v]` = `-(Pi/2) v Sqrt[-v^-2] + ArcTanh[v]`, for vanishing `v ~ lead (x - x0)^r`. The constant is `(Pi/2) Sign[v]` / `-(I Pi/2) Sign[v]` on the real line. It is resolved to a number when the sign of the whole monomial is known: from the side of `x0` (an assumption, or the `+Infinity` remap), for an even `r`, and from `lead`'s numeric or assumed sign. Otherwise the reference form is kept: `Series[ArcTan[1/x], {x, 0, 1}]` = `(Pi/2) x Sqrt[x^-2] - x + O[x]^2`, `Series[ArcCoth[x], {x, 0, 1}]` = `-(Pi/2) x Sqrt[-x^-2] + x + ...`, `Series[ArcTan[1/x], {x, 0, 1}, Assumptions -> x < 0]` = `-Pi/2 - x + ...`.

**Logarithmic series at `x = 0` for special functions**: Some functions have a finite-radius series at the origin built around a single `Log[x]` branch term, with the log baked into the `x^0` coefficient. Naive Taylor-via-`D` cannot reach these (`f(0)` is infinite or the derivatives have poles), so they are emitted from dedicated identities:
- `Series[ExpIntegralEi[x], {x, 0, n}]` returns `EulerGamma + Log[x] + x + x^2/4 + x^3/18 + ... + O[x]^(n+1)`, i.e. `SeriesData[x, 0, {EulerGamma + Log[x], 1, 1/4, ..., 1/(n*n!)}, 0, n+1, 1]` (DLMF 6.6.2: `Ei(x) = EulerGamma + Log[x] + Σ_{k≥1} x^k/(k k!)`). The `EulerGamma + Log[x]` branch term occupies the `x^0` slot. With `Assumptions -> x < 0` the branch term becomes `EulerGamma + Log[-x]`.

**Generalized series in `Log[x]` at `x = 0`**: `LogIntegral[x] = Ei(Log[x])` has *no* ordinary Taylor (or Laurent/Puiseux) series at `x = 0`: as `x -> 0+`, `L = Log[x] -> -Infinity` drives it into Ei's asymptotic regime, so the result is a generalized series whose `x^1` coefficient is itself a series in `1/Log[x]`.
- `Series[LogIntegral[x], {x, 0, n}]` returns `x Σ_{k=0}^{2n+1} k!/Log[x]^(k+1) + O[x]^(n+1)`. For `n = 2` this is `((120 + 24 Log[x] + 6 Log[x]^2 + 2 Log[x]^3 + Log[x]^4 + Log[x]^5) x)/Log[x]^6 + O[x]^3`, matching the reference's `Assumptions -> x > 0` output. Since the only `x`-dependence is the prefactor `E^L = x`, every term carries exactly `x^1`; the coefficient slot is emitted as `Together[Σ k!/Log[x]^(k+1)]`. The reference's no-assumptions form additionally wraps this in a `Floor[Arg[...]]` branch discriminator (to track `Log[1/x]` vs `Log[x]` across the cut); Mathilda emits the principal `x > 0` form by default, or — with `Assumptions -> x < 0` — the `x < 0` form, where every `Log[x]` becomes `Log[-x]` and an additive `I Pi` (the `x^0` term, from `Log[x] = Log[-x] + I Pi`) leads the series: `I Pi + ((120 + 24 Log[-x] + ... + Log[-x]^5) x)/Log[-x]^6 + O[x]^3`.

### Internal padding for symbolic expansion points

The engine computes series at a padded internal order (user order + 12 by default) so that intermediate Laurent/Puiseux operations don't lose accuracy. When the expansion point `x0` is not a literal number, padding is capped at 2 — at a symbolic point the series coefficients are themselves symbolic expressions (e.g. `Cosh[a]`, `Sinh[a]`), and the `O(N^2)` convolution inside `so_inv`/`so_div` would otherwise spin indefinitely on exponentially growing expression trees. This makes cases like `Series[Coth[x], {x, a, 1}]`, `Series[Tanh[x], {x, a, 1}]`, `Series[Sec[x], {x, a, 1}]`, and `Series[1/Cosh[x], {x, a, 1}]` terminate in milliseconds.

**Requested order is guaranteed at a numeric expansion point** (v0.6088).
- **Why it was needed.** The pad of 12 was a guess. Every order of pole that flows through `so_inv`/`so_mul` costs
  one order of relative precision: an `Apart`-merged denominator such as `e^7 + e^8`, or `1/e^k` squared up by
  `so_pow_int`. So a pole of order ≥ 7 used up the pad, and the expansion came back short of the requested O-term.
- **What went wrong.** `Series[Sqrt[(1+e)^2+e^6]/(e^7 (1+e)), {e,0,0}]` gave `1/e^7 + O[e]^-1`, and
  `SeriesCoefficient` read the missing `e^-1` coefficient as 0.
- **The fix.** `do_series_single` now measures any shortfall and re-expands with the pad widened by exactly that
  much, as many rounds as it takes (see "Any number of terms" below). The symbolic-centre pad stays tight on
  purpose; a symbolic centre pays for a wider expansion only when the first one is measurably short.
- **A related fix.** The single-term branch of `so_inv` no longer overstates the precision of a truncated monomial:
  its O-term moves to `order - 2 nmin`.

### Constant inputs

If `f` is free of the expansion variable (e.g. `Series[0, {x, 0, 4}]`, `Series[Sin[y], {x, 0, 4}]`, `Series[a + b^2, {x, 0, 3}]`), `Series` returns `f` verbatim instead of wrapping it in a trivial `SeriesData`.

### Symbolic prefactors

A factor of `x^alpha` with `alpha` symbolic (non-integer, non-rational) is pulled outside the expansion so the remaining body is expanded as an ordinary power series. For example, `Series[x^a Exp[x], {x, 0, 5}]` returns `x^a (1 + x + x^2/2 + x^3/6 + x^4/24 + x^5/120 + O[x]^6)` — a `Times[Power[x, a], SeriesData[...]]` at the expression level, so the `SeriesData` pretty-printer still renders the body and the outer `Times` decorates it with the symbolic prefactor.

**Expansion at regular points of `Arc*` heads**: When `so_apply_kernel_at_zero` can't apply (because the inner series constant `c` is not `0`), the engine falls back to naive Taylor via `D`. This makes `Series[ArcSin[x], {x, 1/2, 3}]`, `Series[ArcTan[x], {x, 2, 2}]`, `Series[ArcSinh[x], {x, 1, 2}]`, etc. work without special-casing each non-zero expansion point.

### Maxima-style algebraic fast paths

- **Monomial binomial** `(a + b x^m)^alpha` with `alpha` non-integer. The generic path factors out `a`, forms `u = (b/a) x^m`, and feeds `(1+u)^alpha` through Horner composition. When `u` is a single-term series (exactly one non-zero coefficient in `SeriesObj` terms) we skip the `O(N^2)` convolution and emit `binomial(alpha, k) * (b/a)^k` directly at exponent `k*m`. This covers `Sqrt[1+x]`, `(1 - x^2)^(1/2)`, `(1+x)^(-1/2)`, `(2 + 3x)^(1/3)`, `(1+x)^n` with symbolic `n`, and Puiseux bases like `(1+x^(1/2))^(1/2)`.
- **split-two-term probe** (`series_split_two_term` in `series.h`). Structural decomposition of `e` into `a + b*x^(p/q)` without running the full series-expansion pipeline. Feeds the Log fast path and the Apart gate; exposed for unit testing.
- **Log fast path**: when `arg` matches `a + b x^(p/q)` with `a, b` both free of `x` and `a != 1`, rewrite `Log[a + b x^c]` as `Log[a] + Log[1 + (b/a) x^c]` and let the `Log1p` kernel compose with a pure monomial. Maxima's `sp2log` uses the same identity.
- **Large Puiseux denominators.** The internal series is dense over its common exponent denominator: one slot per `1/q` step, so a large `q` costs slots in proportion. There is no fixed slot limit; the factors `t^(p/q)` of the expansion monomial (`x`, `x - x0`, or `1/x` at `Infinity`) are peeled off a product first whenever the grid would be fine (more than 65536 slots -- a strategy choice), the cofactor is expanded on its own grid, and its `SeriesData` is re-indexed onto the common denominator. A monomial is then one coefficient whatever `q` is: `Series[1/k^(1 + 10^-13), {k, Infinity, 4}]` is `SeriesData[1/k, 0, {1}, 10000000000001, 40000000000001, 10000000000000]`, and `Series[x^(1/1000000), {x, 0, 4}]` is `SeriesData[x, 0, {1}, 1, 4000001, 1000000]`. The O-term follows the ordinary convention (terms below `n + 1/D`). When the re-indexed list would be longer than 65536 slots, nearly all zeros, the peeled power stays a prefactor, as for a symbolic exponent: `Series[x^(1/1000000) Sin[x], {x, 0, 4}]` is `x^(1/1000000) (x - x^3/6 + O[x]^5)` -- a presentation choice between two complete answers; `SeriesData` arithmetic that would spread a few coefficients over that many slots likewise keeps the product as written. A grid that is intrinsically fine, such as `x^(1/1000000) + x` or `(x + x^2)^(1/1000000)`, is expanded densely: it costs time and memory in proportion to `q` (a few seconds and a list of 2000001 slots for `x^(1/1000000) + x` to order 2) but is not refused. A grid known up front to be fine skips straight to the peel, and with it the preprocessing (Apart treated `k^(1/100003)` as a generator of degree 100003 and did not finish). Only a grid that cannot exist is refused: a common denominator or an exponent past 64-bit integers reports `Series::pgrid`, and more slots than the machine's memory (or an active `MemoryConstrained`) can hold reports `General::nomem`.
- **Apart preprocessing**: if the input contains `Power[p(x), -n]` for `p` a polynomial in `x`, run `Apart[f, x]` to decompose into partial fractions before expanding. Composite denominators like `1/((1-x)(1-2x)(1-3x))` then break up into geometric-series pieces that hit the monomial fast path. Gated by a polynomial check so non-rational denominators (e.g. `1/(Exp[x] - 1 - x)`) bypass Apart and fall through to the generic `so_inv` path. Also skipped when the input carries an **irrational algebraic number** (a radical of a literal number such as `Sqrt[3]` or `(-1)^(1/3)`, a `Root`, an `AlgebraicNumber`): Apart treats such a constant as an independent transcendental, never applies `Sqrt[3]^2 = 3` in its partial-fraction linear solve, and its cost grows steeply with the denominator's degree. The double pole of `1/(1 + x^2 + x^4)^2` at `1/2 + I Sqrt[3]/2`, shifted to `w^2 (6 - 6 I Sqrt[3] + ...)` of degree 8, spent over 120 s in Apart; the direct `so_inv` inversion takes milliseconds.

**Branch-point expansion for inverse trig / hyperbolic heads** (reference-faithful). All eight `Arc*` heads expand at their branch points. Two mathematical families:

- **Family A — square-root branches** (derivative ~ `1/Sqrt[(x - x0) * linear]`): `ArcSin` / `ArcCos` at `x = ±1`; `ArcSinh` at `x = ±I`; `ArcCosh` at `x = ±1`. Output is a Puiseux series with `den = 2` and no `Log` term, wrapped as `f(x0) + (-1)^Floor[(Pi/2 - Arg[x - x0])/(2 Pi)] SeriesData[...]`; the `(-1)^Floor[...]` factor is `1` on the principal sheet near `x0` and flips the sign of the square root across the cut. Derived from the identities `ArcCos[1 - s] = Sqrt[2s] · Σ b_k s^k / (2k+1)`, `b_k = (2k)! / (8^k (k!)^2)`, `ArcSinh[σI + u] = σ·I·π/2 + 2 ArcSinh[Sqrt[u / (2σI)]]`, and the principal-branch `ArcCosh[1 + u] = 2 ArcSinh[Sqrt[u/2]]`.
- **Family B — logarithmic branches** (derivative has a simple pole at `x0`): `ArcTan` / `ArcCot` at `x = ±I`; `ArcTanh` / `ArcCoth` at `x = ±1`. Each head is, exactly, `base + L Log[X u] + (regular Log1p part)` with `u = x0 + q (x - x0) - x0` the inner series (`q` its linear coefficient) — e.g. `ArcTanh[1 + u] = (Log[2 + u] - Log[-u])/2`, `ArcTan[I + u] = I/2 (Log[2 - I u] - Log[I u])`, the principal-`Log` definitions the numeric kernels use, cuts included (`ArcTanh[2.] = 0.549 - I Pi/2`). The singular log is split as `Log[X q t] = Log[X q] + Log[t]`, exact for `t = x - x0 > 0`, so the constant carries `L Log[X q]` (the slope `q` matters: `ArcTanh[1 + 2 I t]` has constant `I Pi/4`). Off that ray the split jumps by `2 Pi I`, and the output carries the jump additively, as the reference writes it: `2 Pi I L K` with `K = -Ceiling[(Arg[X q] + Arg[x - x0] - Pi)/(2 Pi)]` (0 for `x - x0 > 0`). With `Assumptions -> x > x0` / `x < x0` the side is known and the constant is resolved directly, with no `Ceiling` term. Composed (nested) expansions use the `x - x0 > 0` sheet.

The handler fires when the inner series at `x0` is exactly `c + q (x - x0)` (constant plus linear, with `q ≠ 0`) and `c` matches the branch-point value. For nested cases (e.g. `Sin[ArcSinh[x]]` near `x = I`), composition is preserved by emitting a constant-inside `SeriesObj` instead of the wrapper.

Examples:

`Normal[Series[ArcTanh[x], {x, 1, 3}]]` preserves the `Log[x - 1]` term and the branch correction — `Normal` collapses the inner `SeriesData` but the surrounding `Plus` passes through unchanged (matching the reference).

**Leading coefficients at an algebraic point are zero-tested.** Expanding about an algebraic point can leave a vanishing coefficient unreduced — `1 + x^2 + x^4` about `x0 = (-1)^(1/3)` has constant term `1 - (-1)^(1/3) + (-1)^(2/3)`, which is `0` (`x0^2 = x0 - 1`) though no evaluation rule says so. Every reader of a leading coefficient (series inverse, fractional power, `Log`) first zero-tests leading coefficients that are exact numeric constants but not literal numbers, so `Series[1/(1 + x^2 + x^4)^2, {x, (-1)^(1/3), -1}]` has its double pole and `Residue` at such a point is not `0`. Inexact coefficients are never tested (smallness is not zero), and a literal leading coefficient costs nothing.

### Naive-Taylor fallback

For expansion points that are not branch points (e.g. `Series[ArcSinh[x], {x, 1 + I, 3}]`, `Series[ArcSin[x], {x, 1/2, 3}]`), `series_expand` falls back to naive Taylor via repeated `D`. The fallback caps iterations and bails out on `Infinity` / `Indeterminate` derivatives so unknown heads cannot spin the engine. The singularity probe **evaluates** the substituted `f^(k)(x0)` with arithmetic warnings muted before testing for infinities, so an *unevaluated* pole produced by the substitution (e.g. `f[1/x]` at `x = 0` becoming `f[1/0]`) collapses to `ComplexInfinity` / `Indeterminate` and is detected cleanly — it no longer spills a spurious `Power::infy: 1/0` to stderr before the guard fires. So heads with no recognised expansion at the requested point (e.g. `Series[Gamma[x], {x, Infinity, 2}]`) return unevaluated silently rather than with a stray warning.

### Branch points, non-analytic heads and asymptotics (v0.7428–v0.7442)

Every expansion below is checked numerically on both sides of each cut and in
complex directions about the point.

- **Square-root branch points** of `ArcSin`, `ArcCos`, `ArcSinh`, `ArcCosh` carry
  the radical exactly as `Sqrt[K (x - x0)]/Sqrt[x - x0]` in the coefficients
  (`Series[ArcSin[x], {x, 1, 1}]` is `Pi/2 - Sqrt[2] Sqrt[1 - x] (x - 1)^(1/2)/
  Sqrt[-1 + x] + O[x - 1]^(3/2)`), a plain constant when `K > 0` or the side of `x0` is
  known; `f(x0)` sits inside the `SeriesData`, and the same expansion is used
  composed under another head (`2 ArcSin[x]`). `ArcCosh`, cut along the real
  axis at `-1` and at a zero of its argument, uses `Sqrt[z - 1]/Sqrt[1 - z]
  ArcCos[z]`.
- **Logarithmic branch points** (`ArcTanh`/`ArcCoth` at `+-1`, `ArcTan`/`ArcCot`
  at `+-I`) keep the sheet correction when composed; the `+-Pi/2` constant of
  `ArcCot[v]`, `ArcCoth[v]` follows a complex leading coefficient.
- **`Log` and fractional powers of `c + w`**, `c` a negative real and `w` a tail
  with non-real coefficients, follow the side of the cut through the locally
  constant unit `Sqrt[-1/P] Sqrt[P] = +-I` (`P` the tail up to its first
  non-real coefficient), a constant when the side is known. A residue read off
  such an expansion carries the unit too.
- `Exp`/`Sinh`/`Cosh` of a series whose constant holds `r Log[x - x0]` apply it
  as `(x - x0)^r` (`Series[Exp[Log[x] + x], {x, 0, 3}]` is `x + x^2 + x^3/2 +
  O[x]^4`).
- **Non-analytic heads.** `Abs`, `Sign`, `Re`, `Im`, `Conjugate`, `Arg` are kept
  as factors outside the series (`Series[Abs[x - 1] Exp[x], {x, 0, 3}]` is
  `Abs[-1 + x] (1 + x + x^2/2 + x^3/6 + O[x]^4)`) unless the assumptions make
  the argument real near `x0` with a known nonzero sign there. `Max`, `Min`,
  `Clip`, `Boole`, `Floor`, `Ceiling`, `Round`, `IntegerPart`, `FractionalPart`,
  `Mod`, `Quotient` expand on the branch they take at `x0` and decline at a jump,
  including a jump inside a `Piecewise`/`If` condition. A Taylor coefficient is
  never a `Derivative` of one of these heads.
- **New expansions.** `BesselJ`/`BesselI` of symbolic or fractional order at a
  zero of the argument (`x^n SeriesData[...]`, through
  `Hypergeometric0F1Regularized`, which also expands); symbolic powers of a
  vanishing base (`Series[Sin[x]^a, {x, 0, 4}]` is `x^a (1 - a x^2/6 + ...)`)
  `LogGamma` at `0`; `PolyLog[2, u]` at `u = 1`; `LogIntegral` at `1`; Stirling
  expansions at `Infinity` of products of `Gamma`, `Factorial`, `Pochhammer`,
  `Binomial` (`Gamma[x]` is `E^(x (-1 + Log[x])) (Sqrt[2 Pi] Sqrt[1/x] + ...)`)
  `Gudermannian`, `Haversine`, `DawsonF`, `BarnesG` and their inverses through
  their new derivative rules.
- **Truncated sums** (`Zeta` at its pole, `WeierstrassP`, Kelvin, `ExpIntegralE`,
  `BesselY`) count their terms from the valuation of the inner argument, so a
  Puiseux argument such as `x^(1/4)` no longer loses terms; `Zeta` at `0` gives
  `Derivative[k][Zeta][0]/k!` past `k = 3` instead of zeros.
- **At `+-Infinity`** the series variable is always `1/x` with coefficients free
  of `x`; exponential and trigonometric prefactors stay outside
  (`Series[ExpIntegralEi[2 x], {x, Infinity, 3}]` is `E^(2 x) (1/(2 x) + ...)`),
  and the reflection to `-Infinity` substitutes into the coefficients too
  (`Series[ArcSinh[x], {x, -Infinity, 4}]` has the constant `-Log[2] + Log[-1/x]`).
  `Erf`, `Erfc` and the Fresnel integrals keep their exponential or oscillatory
  tails; `Tanh` is `+-1 + O[1/x]^(n+1)`. The hand-written expansions need
  constant parameters (`BesselJ[x, x]` stays unevaluated); `BesselJ`/`BesselY`
  at order 1 state their `O(x^-3/2)` error; `BesselK[nu, c x]` at `0` and
  `CosIntegral`/`CoshIntegral` at `0` use the principal branch on the whole cut
  plane.
- **Driver.** A short expansion widens its internal order (symbolic centres
  included) until the requested order is reached; the leading-term form and an
  expansion whose denominator vanishes to the whole internal order derive the
  order they need from a valuation (`Series[x^13/(1 - x), x -> 0]` is
  `x^13 + O[x]^14`, `Series[1/(x^20 + x^21), {x, 0, 0}]` is the Laurent series
  from `x^-20`; see "Any number of terms"). Multivariate `Series` expands the
  inner variables whatever shape the outer result has. `ComplexInfinity` and
  complex `DirectedInfinity` centres expand a rational function in `1/x` and
  otherwise stay unevaluated. There is no order limit (`Series::ordlim` is
  gone): an order the machine cannot hold reports `General::nomem`. A series
  about a complex point prints its base with the centre's signs (`x - 1 - I`).

### Any number of terms

`Series` returns as many terms as it is asked for. No fixed ceiling refuses an
order, truncates a kernel, or lowers the `O`-term: an expensive expansion runs
and takes longer, and `TimeConstrained` / `MemoryConstrained` are the way to
bound it (every long loop polls them, so
`TimeConstrained[Series[Exp[x], {x, 0, 10^7}], 1]` returns `$Aborted` within
about a second, and `MemoryConstrained[Series[Exp[x], {x, 0, 10^8}], 10^8]`
aborts up front).

- **Removed limits.** The dense-grid maximum of 65536 slots behind
  `Series::ordlim` (`Series[Exp[x], {x, 0, 10^5}]` was refused); the
  symbolic-inverse size budget that stopped early and moved the `O`-term down
  the 1024-term and order-200 gates of the truncated-sum rewrites (`Zeta` at its
  pole, `WeierstrassP`, `BesselY`, `KelvinKer`/`Kei`, `ExpIntegralE`); the
  4096-term limit of `f[SeriesData]` composition; the 20-term limit of
  Taylor-via-`D` and of the outer Taylor composition (they returned fewer terms
  than requested); the 40-term limit of the `MeijerG` Slater sum (the series
  built from it had wrong coefficients past `x^40`); the round limits and the
  work budget of the widening loops; `SeriesCoefficient`'s bounded
  re-expansion.
- **Widening.** A measured shortfall widens by exactly the shortfall. A
  denominator (or fractional-power base) that vanishes to the whole internal
  order, and a leading-term call whose coefficients are all zero, derive the
  needed order from the valuation of that part alone: products, powers and
  compositions add and multiply valuations, `F[u]` with `u -> 0` has the
  valuation of `u` times the order of the zero of `F`, and a sum whose terms all
  depend on `x` only through one inner expression `w` (a composition `g[f[x]]`
  written out as a sum) has `m v(w)`, `m` the valuation of the sum as a function
  of `w`. The deep cancellation `f[g[x]]/g[f[x]]` of the ISSAC '97 family, whose
  denominator vanishes to `x^165`, widens to that order in one step. Only when
  no valuation can be derived does the order double.
- **Termination.** An expression analytic at the point (or Laurent or Puiseux
  there) and not identically zero has a finite valuation, so the widening
  reaches it. An identically zero expression is settled by the zero test after
  the first blind round: `Series[Sin[x]^2 + Cos[x]^2 - 1, x -> 0]` is `0`, and
  `1/(Sin[x]^2 + Cos[x]^2 - 1)` stays unevaluated at once. An essential
  singularity (`Exp[-1/x^2]`) declines structurally and never widens. A
  shortfall that does not shrink between two rounds (a kernel whose series is
  inherently finite) keeps its honest `O`-term.
- **Strategy thresholds that remain** choose between complete methods and never
  change the answer: the plain versus polynomial-numerator recurrence of the
  symbolic inverse, the numeric (`series_numeric.c`, up to order 4096) versus
  exact path for inexact input, and the 65536-slot peel / presentation choice
  for fine Puiseux grids.
- **Speed at large orders.** Rational compositions with `Exp`, `Log`, `Sin`,
  `Cos`, `Tan`, `Sinh`, `Cosh`, `Tanh`, `ArcTan`, `ArcTanh`, `ArcSin`,
  `ArcSinh` use FLINT's Newton-iteration series functions instead of a kernel
  composition; repeated subexpressions are expanded once per call (a memo keyed
  by expression and order); the symbolic inverse runs on FLINT multivariate
  polynomials over the coefficients' symbols and kernels.

### Exact arithmetic over Q

When every coefficient is a rational number -- a polynomial or rational
function with rational coefficients, the elementary functions at `0` and their
compositions -- products, inverses, integer powers and compositions with
`Exp`/`Sin`/`Cos`/`Sinh`/`Cosh`/`ArcTan`/... run as truncated polynomial
arithmetic over Q (FLINT `mullow`, `inv_series`, `pow_trunc`,
`compose_series`). `Series[(x + 1)^2000 (x^2 + x + 1)^1000 (x^4 + x^3 + x^2 +
x + 1)^500, {x, 0, 3000}]` takes about the time of `Expand` of the same
product, and `Series[f[x], {x, 0, 25}]` for a sum of twelve 3-fold Sin/Tan/
Sinh/Tanh compositions about 30 ms. An expanded polynomial at `0` is read off
as its coefficient list, and a rational function over Q is expanded directly
rather than through `Apart`. Series inversion is exact to the requested order
(`SeriesCoefficient[Series[1/(1 - x - x^2), {x, 0, 100}], 100]` is
`Fibonacci[101]`), symbolic coefficients included: past a short expansion, or
once the plain recurrence's unexpanded coefficients start to nest, the
numerators `c_k = b_k a0^(k+1)` are computed as canonical polynomials (on FLINT
multivariate polynomials when every coefficient is a polynomial over Q in
symbols and kernels), so `Series[1/(1 + a x + b x^2 + Sin[x]), {x, 0, 200}]`
has all 201 terms.

### Branch switches (unreleased: c-c3)

- Series does not Taylor-expand at a point where its argument switches branch (a
  `Sign`, `UnitStep`, `HeavisideTheta`, `Ramp` or `Arg` argument vanishes there, `Max`/`Min`
  arguments meet, a `Piecewise`/`If`/`Which`/`Boole` condition is on its boundary):
  `Series[Piecewise[{{x, x > 0}}, 0], {x, 0, 3}]` stays unevaluated.
- Under a sign assumption `Arg` of a real argument is `0` or `Pi`, and `ArcSinh` at an
  infinite argument uses the branch of that sign:
  `Series[ArcCsch[x], {x, 0, 1}, Assumptions -> x < 0] = -Log[2] + Log[-x] + O[x]^2`.

## Implementation notes

**Algorithm.** `Series` computes a truncated power series by recursive *series
algebra*. Its only attribute is `Protected`. The arguments evaluate normally,
because the stray `HoldAll` was removed in v0.236. `builtin_series` first checks
that every expansion variable is a symbol (`series_spec_vars_ok`; otherwise
`Series::ivar`). Inexact inputs are rationalised and the result is numericalised
afterwards (`internal_rationalize_then_numericalize`). A `List` first argument
is threaded. An `Assumptions -> assm` option is pulled out of the trailing specs
by its LHS symbol, so it is never mistaken for a leading-term spec `x -> x0`.
`series_effective_assumptions` turns it into an `AssumeCtx`, falling back to the
ambient `$Assumptions` or `Assuming[...]`. With several specs the leftmost
variable is expanded first. Each coefficient is then re-expanded in the remaining
variables, and the assumptions are forwarded.

`do_series_single` does the work for one variable. A body free of `x` is returned
verbatim. `WhittakerM`/`WhittakerW` and `MeijerG`/`BesselK` at `0` or `Infinity`
are rewritten to closed or Slater forms, which the generic path can expand. An
expansion at `-Infinity` is computed *by reflection*: the function expands
`f /. x -> -x` at `+Infinity` and flips the odd-exponent coefficients. At
`+Infinity`, a bank of dedicated emitters (`try_series_*_at_infinity`) supplies
asymptotic expansions that have no Laurent series. The essential factor is kept
symbolic. Covered heads: `ExpIntegralEi`, `ExpIntegralE[1, x]`, `Erf`/`Erfc`/`Erfi`,
`LogGamma` (Stirling), `PolyGamma`, `Zeta` (a truncated Dirichlet head),
`SinIntegral`/`CosIntegral`/`Sinh-`/`CoshIntegral`, `FresnelS`/`FresnelC`, the Airy
functions, `BesselJ`/`Y`/`I`/`K`, `HermiteH` and `ProductLog`. A scaled argument
`c x` with the sign of `c` known from the assumptions selects the branch
(`ArcTan[c x] -> Sign[c] Pi/2 - ...`) or the saturating constant (`Erf`, `Tanh`,
`Fresnel*`, `Erfc`). `ArcCosh`/`ArcSinh` of `c x` with `c < 0` reflect to the
principal branch. At `0` the logarithmic expansions of `ExpIntegralEi`,
`LogIntegral` (a generalized series in `1/Log[x]`), `CosIntegral`, `CoshIntegral`,
`BesselK`/`BesselY` and `LerchPhi` are emitted directly. When the assumptions
prove `x < 0`, these emitters use the `Log[-x]` branch.

On the generic path a rational function in `x` is first `Apart`-decomposed, and a
symbolic `x^alpha` prefactor is peeled off at `0` or `Infinity`. At `Infinity`
the engine then substitutes `x -> 1/u`. The body is expanded to a padded internal
order (`order + 12` at a numeric point, `+ 2` at a symbolic one, so that symbolic
convolution cannot explode) and truncated back to the requested order. The core
routine `series_expand` combines child series with `so_add`, `so_mul`, `so_inv`,
`so_div`, `so_pow_int` and `so_pow_expr`. The binomial `(a + b x^m)^alpha` has a
monomial fast path. Elementary and inverse heads compose known Taylor kernels
(`kernel_coefs` → `so_compose_scalar_kernel`) with the inner series. Reciprocal
heads are rewritten first (`rewrite_reciprocal_head`). The inverse trig and
hyperbolic heads have MMA-faithful branch-point handlers: Puiseux for
`ArcSin`/`ArcCos`/`ArcSinh`/`ArcCosh`, and an explicit `Log[x - x0]` term for
`ArcTan`/`ArcCot`/`ArcTanh`/`ArcCoth`. Both carry the
`(-1)^Floor[(Pi/2 - Arg[x - x0])/(2 Pi)]` discriminator. A head that cannot be
expanded otherwise falls back to `series_taylor_via_D`, which computes
`D^k f(x0)/k!` for up to 20 iterations and gives up when a derivative is infinite.

Assumptions (v0.368) act in four places:

- They give the sign of `x` for the log-branch emitters.
- They resolve the non-analytic heads `Abs`, `Sign`, `UnitStep`, `Sqrt[g^2]` and
  `Conjugate` by the sign of their argument at `x0`, decided through the
  Reduce/CAD bridge.
- They flip the even-order-root sign under `x < 0` (`Sqrt[1 - Cos[x]] -> -x/Sqrt[2]`).
- They clean up the final coefficients with `apply_assumption_rules`, for
  example `Sqrt[a^2] -> a` and `Sqrt[a] -> I Sqrt[-a]` for `a < 0`. No
  `Simplify` search is involved.

**Data structures.** The internal `SeriesObj` holds `x`, `x0`, an owned array of
coefficient `Expr*`, the leading exponent numerator `nmin`, the exclusive O-term
numerator `order`, and a common exponent denominator `den`. Coefficient `i`
multiplies `(x - x0)^((nmin+i)/den)`, so Laurent and Puiseux series share one
representation. `so_rescale`/`so_align_den` reconcile denominators before
arithmetic. `so_to_expr` emits `SeriesData[x, x0, {coefs}, nmin, nmax, den]`. At
infinity the variable is `1/x`. A symbolic prefactor (`E^x`, `x^a`) or an
additive growth head (`(x - 1/2) Log[x] - x + ...`) rides outside the
`SeriesData` at the expression level. Coefficient arithmetic promotes to
GMP-backed rationals on overflow.

**Complexity / limits.** Kernel-path heads are exact and fast. Convolution is
`O(N^2)` in the padded order. The D-path is capped at 20 derivatives and gives
up at singular points. For example, `Series[Gamma[x], {x, 0, n}]` stays
unevaluated, as does `Gamma` at any of its poles, and `Series[Gamma[x], {x,
Infinity, n}]` also stays unevaluated because `Gamma` has no asymptotic series
there. The general non-terminating `WhittakerM`/`WhittakerW` asymptotics are
deferred. A Puiseux base at a genuine branch point is handled only where an
explicit handler exists. This is a symbolic routine with no packed, NDArray or
`Compile[]` surface.

- The expansion is dense (one coefficient slot per exponent), so an order no machine can hold -- `Series[x, {x, 0, 2^62}]` -- emits `General::nomem` and throws the memory `SystemException` rather than sizing the buffer unchecked; a constant is still returned verbatim at any order (audit Series#1, v0.6708).
- `Protected` only — **`Series` does not hold its arguments**, matching the reference (and `Limit`, `D` and `NSeries` here). So a *named* argument behaves exactly like the literal it stands for: `s = {x, 0, 3}; Series[Exp[x], s]` expands, `Series[Exp[x], Sequence @@ {{x, 0, 3}}]` splices, `l = {Sin[x], Cos[x]}; Series[l, {x, 0, 2}]` threads into a list of two series just as the literal list does, and a call that cannot be expanded echoes the evaluated argument rather than the name. (Through v0.235 these all froze: `Series` carried a stray `HoldAll`.)
- **A variable naming a symbol is resolved**, because that is what ordinary argument evaluation does: `Module[{w}, w = Unique["w"]; Normal[Series[Sqrt[1 + w^4], {w, 0, 4}]]]` expands in the generated symbol and gives `1 + w11^4/2`. This matters for any `.m` routine that expands in a freshly generated symbol — without the resolution the symbol does not occur in the expression at all, the expression is *constant* in it, and the "series" is the input itself, returned silently with no message. `SeriesCoefficient` resolves the same way.
- **Compound expansion variables** (v0.6130). As in the reference, the variable may be any expression that is not a numeric quantity and not built by `Plus`, `Times` or `Power`: `g[q]`, `a[1]`, `Log[y]`, `Derivative[1][f][x]`. Like `D`, the variable is treated as an independent symbol: it is replaced by a fresh symbol in the body and the spec, the expansion runs on that, and the variable is put back, so `Series[f[g[q]], {g[q], 0, 2}]` is `SeriesData[g[q], 0, {f[0], f'[0], f''[0]/2}, 0, 3, 1]`. `x^2`, `x + y` and `Sin[2]` still give `Series::ivar`. `SeriesCoefficient` accepts the same variables.
- **Otherwise the expansion variable must be a symbol.** Anything else — a variable carrying a numeric value, or a literal non-symbol of the excluded shapes — declines with `Series::ivar` / `SeriesCoefficient::ivar` (`5 is not a valid variable.`) and leaves the call unevaluated, as in the reference and as `NSeries` already did. Nothing downstream type-checks the variable, so this is a correctness gate rather than tidiness: with `x = 5` in scope the spec is `{5, 0, 3}`, the "free of x" early-out cannot fire for a literal that occurs in the body, and the Taylor engine would otherwise answer `Series[Sin[5], {5, 0, 3}]` = `5 - 1/6 5^3 + O[5]^4`. A second argument that is no spec at all (`Series[f, x]`), and an unrecognised option name, are left unevaluated *silently*, as before. The message is capped at three consecutive appearances per head and re-armed by the next well-formed call, because the iterator heads are `HoldAll` and bind a fresh value per step — `Plot[Normal[Series[Sin[x], {x, 0, 5}]], {x, 0, 1}]` would otherwise print one line per sample point. That spelling needs `Plot[Evaluate[...], ...]`, exactly as in the reference.
- Products and integer powers of series whose coefficients are all machine
  reals (or exact zeros) are convolved in doubles, in the same order as the
  general coefficient loop (so with the same values), instead of evaluating a
  `Times` and a `Plus` per coefficient pair: `s^30` of a 30-term machine series
  1 ms -> 0.04 ms. A non-normal intermediate (overflow, underflow) takes the
  general path.
- An elementary kernel (`Sin`, `Exp`, `Log`, ...) of a rational monomial
  argument `c (x - x0)^e` is the kernel's own coefficient list rescaled,
  `K_k c^k` at `(x - x0)^(k e)`. It is built that way rather than through
  FLINT's `compose_series` and the two coefficient conversions around it. The
  coefficients are the same exact rationals: an exact
  `Series[(2 Sin[z])^20, {z, 0, 30}]` went from 0.51 ms to 0.33 ms.
- **Inexact analytic input is expanded numerically.** `Series` of an
  expression carrying machine or MPFR numbers rationalizes it as before (so
  `0.1` still means `1/10`). When the expansion is a plain Taylor series of
  `Plus`, `Times`, `Power`, `Exp`, `Log`, `Sin`, `Cos`, `Sinh` and `Cosh`, it is
  then computed in MPFR at the answer's precision plus guard bits, rather than
  exactly and numericalized afterwards. Each coefficient carries a bound on the
  size of the terms summed into it. A coefficient below that bound's rounding
  level is the exact expansion's zero (`Cos[x]^2 + Sin[x]^2 - 1.` gives
  `0.` coefficients, not rounding noise). If a coefficient cannot be resolved
  to the answer's precision, or the expansion has a pole, a branch point, a
  symbolic parameter or a complex constant, the call takes the exact round
  trip. The result has the same form as before: full coefficient list, `nmin`
  0, numericalized zeros, input precision kept. At arbitrary precision the
  series is numericalized as a whole, exact zeros included, as the round trip
  does. Its zeros then carry the guard accuracy (`0``49.` for 30-digit input),
  not that of a bare `N[0, 30]`. Accuracy-30 zeros cost a 110 × 110
  Schroeder solve 10 of its 60 digits through significance arithmetic. The values are now correctly
  rounded. The old route evaluated the symbolic coefficient in doubles, so
  `Series[(2.^(z/2 + 1) - 2)^3, {z, 0, 5}]` gave
  `0.33302465198892944` at `z^3` where `Log[2]^3 = 0.333024651988929479...`.
  The exact route spelled `2^(z/2 + 1)` with `Log[2]^k` symbolically, which is
  where the time went. `Series[(2.^(z/2 + 1) - 2)^30, {z, 0, 30}]` went from
  30 ms to 0.1 ms. The same at 60 digits and order 110 went from ~0.6 s to
  under 1 ms per power. Powers use Miller's recurrence, which is O(n^2) for any
  exponent. A small integer power whose high-order coefficients cancel in that
  recurrence is recomputed by convolution.
- Threaded over lists: `Series[{f1, f2, ...}, spec]` becomes `{Series[f1, spec], Series[f2, spec], ...}`.
- **A function of a Puiseux argument.** `f[..., g(x), ...]` with `g` the only
  argument that depends on `x`, `g = g0 + u` a Taylor or Puiseux series
  (`u -> 0`), and `f` analytic in that slot at `g0` expands as
  `Sum_k f^(k)(g0)/k! u^k`, the derivatives taken in the slot. The
  Taylor-via-`D` fallback cannot do this, because the composite's
  `x`-derivatives are already infinite at `x0`. So every head without its own
  kernel was left unexpanded: `Series[Erf[Sqrt[x]], {x, 0, 2}]` is now
  `(2 Sqrt[x])/Sqrt[Pi] - (2 x^(3/2))/(3 Sqrt[Pi]) + O[x]^(5/2)`,
  `EllipticF[Sqrt[x], m]` is `Sqrt[x] + 1/6 m x^(3/2) + O[x]^(5/2)`, and
  `Gamma[1 + Sqrt[x]]`, `EllipticPi[n, Sqrt[x], m]`,
  `ExpIntegralEi[1 + Sqrt[x]]` and `EllipticF[ArcSin[Sqrt[2/(z - 1)]], m]` at
  `z = Infinity` all expand. Analyticity is read off the derivatives: every
  `f^(k)(g0)` must be finite. A `Derivative` of a non-analytic head (`Abs`,
  `Sign`, `Re`, `Clip`), a `Piecewise` (`Floor`, `Round`, `UnitStep`) or a
  `DiracDelta` (`HeavisideTheta`) declines, and so does a pole or branch point
  at `g0`. A `Derivative` of any other symbol is a formal Taylor coefficient,
  as Taylor-via-`D` gives for `g[x]` (issue #285): an undefined `g` is
  expanded formally, so `Series[g[Sqrt[y]], {y, 0, 1}]` is
  `SeriesData[y, 0, {g[0], g'[0], g''[0]/2}, 0, 3, 2]`, and
  `g[y^(1/3)]`, `g[a + Sqrt[y]]`, `g[b, Sqrt[y]]` (a `Derivative[0, k]`
  coefficient), `g'[Sqrt[y]]` and `Zeta[2 + Sqrt[x]]` (`Zeta'[2]`) expand
  the same way.
- Handles Taylor expansions for smooth functions, Laurent expansions where the function has a pole at `x0`, Puiseux expansions for fractional-power cases such as `Sqrt[Sin[x]]`, and logarithmic expansions for cases like `x^x` where `Log[x]` survives as a symbolic coefficient.
- `Gamma`, `PolyGamma` and `Beta` expand at their **poles** (an argument whose
  value at `x0` is a non-positive integer `−n`). The argument is shifted off the
  pole by the functional equations `Gamma[u] = Gamma[u+n+1]/(u (u+1) ... (u+n))`
  and `PolyGamma[m,u] = PolyGamma[m,u+n+1] − (−1)^m m! Σ_{k=0}^{n} (u+k)^−(m+1)`,
  and `Beta` is written as its Gamma ratio. So `Series[Gamma[s], {s,0,1}]` is
  `1/s − EulerGamma + (EulerGamma² + Pi²/6) s/2 + O[s]^2` and
  `Series[PolyGamma[s], {s,0,1}]` is `−1/s − EulerGamma + Pi² s/6 + O[s]^2`.
  Before, these were left unevaluated, and so `Limit` could not resolve
  `Limit[Gamma[s] Sin[s], s → 0]`.
- `PolyLog[s, u]` (order `s` free of the variable) expands where `u` vanishes by its defining series `Sum u^k/k^s`, composed through `u`'s own series: `Series[PolyLog[2, t], {t, 0, 3}]` = `t + t^2/4 + t^3/9 + O[t]^4`, `Series[PolyLog[3, 2 t^2], {t, 0, 4}]` = `2 t^2 + t^4/2 + O[t]^5`. Taylor via `D` cannot reach it (`Li_(s-1)(u) u'/u` is 0/0 at `u = 0`), so this also decides limits such as `Limit[Log[t] PolyLog[2, t], t -> 0]` = `0`, the endpoint values of the polylogarithm ladder.
- Symbolic parameters in exponents are supported: `Series[(1 + x)^n, {x, 0, 4}]` returns the binomial expansion with `n` kept unexpanded.
- Approximate numeric coefficients flow through series arithmetic unchanged.
- For unknown heads (e.g. `f[x]` where `f` has no rules), the engine falls back to naive Taylor via `D` at the expansion point; the coefficients appear as `Derivative[k][f][x0]`.
- **Assumptions** — `Series` honours assumptions through the same three channels as `Limit` and `PossibleZeroQ`: the `Assumptions -> assm` **option** (matched by its LHS symbol `Assumptions`, so it is not confused with a leading-term spec `x -> x0`), an ambient **`Assuming[assm, ...]`** scope, and a direct **`$Assumptions`** assignment (e.g. via `Block[{$Assumptions = assm}, ...]`). The option overrides the ambient value; a `True`/`Automatic`/inconsistent/uninformative assumption reproduces the assumption-free result byte-for-byte. Assumptions reach the expansion in three places:
  - *Sign of the expansion variable* — selects the branch of the logarithmic expansions at `x = 0` (`ExpIntegralEi`, `LogIntegral`, `CosIntegral`, `CoshIntegral`). Under `x < 0` (proved by the assumption context) `Log[x]` is emitted as `Log[-x]`; otherwise the principal `x > 0` form is used.
  - *Non-analytic heads, resolved by the sign at the expansion point* — `Abs[g]`, `Sign[g]`, `UnitStep[g]`, `Sqrt[g^2]`, `Conjugate[g]` have no Taylor series, but collapse to an analytic form once the assumptions pin the argument's sign or reality: `Series[Abs[x], {x, 0, 3}, Assumptions -> x > 0]` = `x + O[x]^4` (and `-x + O[x]^4` for `x < 0`); `Sign[x] -> ±1`, `UnitStep[x] -> 1`/`0`, `Conjugate[x] -> x` for real `x`. When the argument is not the bare variable, the branch is fixed by the sign of `g` **at the expansion point** `g(x0)`, since `Abs`/`Sign`/`UnitStep` are locally smooth/constant wherever the argument is nonzero: `Series[Abs[x - a], {x, 0, 2}, Assumptions -> a > 0]` = `a - x` (because `(x-a)|_{x=0} = -a < 0`), and `x - a` for `a < 0`. The sign query at the point goes through the Reduce/CAD bridge, so a compound value like `-a` or `b - c` (under `b > c`) is decided, not just a bare signed symbol. Without an assumption these fall back to the naive `Derivative[Abs][0]` Taylor row, as before.
  - *Even-order roots under `x < 0`* — when the radicand vanishes to an even order `2m` at the origin, the series machinery factors the leading monomial and takes the principal `+` root, giving `x^m`; for real `x < 0` the true value is `|x|^m`, so an **odd** extracted exponent flips the whole series sign. Under `x < 0`: `Series[Sqrt[1 - Cos[x]], {x, 0, 2}]` = `-x/Sqrt[2]` (vs `x/Sqrt[2]` for `x > 0`), and `Series[Sqrt[x^4 + a x^2], {x, 0, 3}, Assumptions -> a > 0 && x < 0]` = `-Sqrt[a] x - x^3/(2 Sqrt[a])`. This is the "hidden square" generalization of the explicit `Sqrt[x^2] -> ±x` handler (the radicand need not be literally `g^2`).
  - *Coefficient cleanup* — the final coefficients are simplified under the assumptions via the shared `apply_assumption_rules` rewriter (no `Simplify` search): `Sqrt[a^2] -> a`, `Abs[a] -> a` (for `a > 0`; `-a`/`Abs[a]` for `a < 0`/real), `(a^2)^r -> a^(2r)`, `Log[a^p] -> p Log[a]`, `Sign[a] -> ±1`, the principal imaginary branch of a half-integer power of a negative real `a^(p/2) -> I^p (-a)^(p/2)` (so `Sqrt[a] -> I Sqrt[-a]`, `1/Sqrt[a] -> -I/Sqrt[-a]` for `a < 0`), and integer/parity facts such as `Cos[n Pi] -> (-1)^n`. So `Series[Sqrt[a^2 + x], {x, 0, 2}, Assumptions -> a > 0]` = `a + x/(2a) - x^2/(8 a^3) + O[x]^3`, whereas the no-assumption form keeps `Sqrt[a^2]`; and `Series[Sqrt[a - x], {x, 0, 1}, Assumptions -> a < 0]` = `I Sqrt[-a] + (I/2) x/Sqrt[-a]` (vs the real branch `Sqrt[a] - x/(2 Sqrt[a])` for `a > 0`). Only subterms keyed on a proven symbol are touched (a coefficient free of such symbols — the entire no-assumption case — is returned unchanged), and `Element[a, Complexes]` correctly leaves `Sqrt[a^2]` alone.

  The assumption is forwarded into each inner variable for multivariate expansions.

**Attributes:** `Protected`.

## References

**See also:** [Normal](../../data-structures/Normal/), [O](../../power-series/O/), [SeriesData](../../power-series/SeriesData/), [ArcTan](../../elementary-functions/ArcTan/), [ArcCot](../../elementary-functions/ArcCot/), [Limit](../../calculus/Limit/), [Protected](../../expression-information/Protected/), [D](../../calculus/D/)

- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (Kluwer, 1992), ch. 3.
- Joel S. Cohen, *Computer Algebra and Symbolic Computation: Mathematical Methods* (A K Peters, 2003).
- NIST Digital Library of Mathematical Functions (DLMF), §5.11, §6.6, §6.12, §7.12 — asymptotic and logarithmic expansions used by the special-function emitters.
- Source: [`src/calculus/series.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/series.c)
- Specification: [`docs/spec/builtins/power-series.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/power-series.md)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)

## Notes & additional examples

### Notes

- `Series[f, {x, x0, n}]` returns a `SeriesData` object covering Taylor, Laurent
  and Puiseux expansions. At infinity it also gives asymptotic forms, in which a
  symbolic prefactor (`E^(-x^2)`) or an additive head (`Log[x]`) multiplies or
  adds to a series in `1/x`. Apply `Normal` to drop the O-term.
- Attributes: `Protected` only. `Series` does **not** hold its arguments, as in
  Mathematica, so a named spec `s = {x, 0, 3}` works. The expansion variable
  must be a symbol; anything else emits `Series::ivar`.
- `Assumptions -> assm` (or an ambient `Assuming` / `$Assumptions`) selects
  branches. It decides the `Log[x]` vs `Log[-x]` form at `0`, resolves `Abs`,
  `Sign`, `UnitStep` and `Sqrt[g^2]` by the sign of their argument at `x0`, picks
  the sign of even-order roots under `x < 0`, and picks the branch for scaled
  arguments `c x` at infinity. Uninformative assumptions reproduce the
  assumption-free result exactly.
- `{x, -Infinity, n}` is computed by reflecting to `+Infinity`.
- Dedicated asymptotic expansions at infinity exist for `ExpIntegralEi`,
  `ExpIntegralE[1, x]`, `Erf`/`Erfc`/`Erfi`, `LogGamma`, `PolyGamma`, `Zeta`, the
  sine/cosine/hyperbolic integrals, `FresnelS`/`FresnelC`, the Airy and Bessel
  families, `HermiteH` and `ProductLog`.
- Limitation: `Gamma` is not expanded at its poles or at infinity. Expand
  `Gamma[x + 1]/x` instead of `Gamma[x]` at `0`.
- Limitation: `StieltjesGamma[n]` (from the `Zeta` expansion) has no numerical
  value in this build.
- See also: `Normal`, `SeriesCoefficient`, `SeriesData`, `Limit`, `Residue`,
  `NSeries`.
