# StruveH

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StruveH[nu, z]`**

gives the Struve function H\_nu(z), the particular solution of the inhomogeneous Bessel equation with forcing (z/2)^(nu+1).

**`StruveH[nu, 0] = 0 for real nu > -1 and nu = -3/2, -5/2, ...; 2/Pi at`**

<details>
<summary>Notes</summary>

H\_nu(z) = (z/2)^(nu+1) (2/(Sqrt\[Pi\] Gamma\[nu+3/2\])) 1F2(1; 3/2, nu+3/2; -z^2/4). nu = -1; ComplexInfinity for other nu \< -1. A half-odd-integer order nu = n + 1/2 reduces to elementary functions (sin, cos, powers); a negative integer order -n to (-1)^n StruveH\[n, z\] plus a Laurent polynomial (StruveH\[-1, z\] = 2/Pi - StruveH\[1, z\]). D\[StruveH\[nu, z\], z\] = ((z/2)^nu/(Sqrt\[Pi\] Gamma\[nu+3/2\]) + StruveH\[nu-1, z\] - StruveH\[nu+1, z\])/2. Numericizes to arbitrary precision via FLINT/arb (the regularized 1F2, rigorous, all nu and complex z; Y\_nu + K\_nu asymptotic for large |z|), and at machine precision via a double kernel for real and complex z (series, double-double series, Y\_nu + K\_nu with K\_nu asymptotic or by its Laplace integral) that also serves the packed/NDArray and Compile\[\] paths. Listable.

</details>

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= StruveH[0, 1.5]
Out[1]= 0.736723

In[2]:= N[StruveH[1, 13/10], 30]
Out[2]= 0.320123145976420239523940396177

In[3]:= StruveH[1, {0.5, 1., 2.}]
Out[3]= {0.0521737, 0.198457, 0.646764}

In[4]:= {StruveH[-3/2, 2.], StruveH[-5/2, 2.]}
Out[4]= {-0.491294, 0.223925}
```

### Applications (10)

No closed form is substituted for exact symbolic input

```mathematica
In[5]:= StruveH[1/2, x]
Out[5]= Sqrt[2]/(Sqrt[Pi] Sqrt[x]) - (Sqrt[2] Cos[x])/(Sqrt[Pi] Sqrt[x])
```

Machine value from the double series kernel

```mathematica
In[6]:= StruveH[0, 1.5]
Out[6]= 0.736723
```

The Poisson-type integral (2/π)∫ sin(z cos θ) dθ gives the same number

```mathematica
In[7]:= NIntegrate[2/Pi Sin[1.5 Cos[t]], {t, 0, Pi/2}]
Out[7]= 0.736723
```

Agreement with the elementary half-integer form, to rounding

```mathematica
In[8]:= StruveH[1/2, 2.] - Sqrt[2/(Pi 2.)] (1 - Cos[2.])
Out[8]= 1.11022*^-16
```

Arbitrary precision through the regularized 1F2 in arb

```mathematica
In[9]:= N[StruveH[1, 13/10], 40]
Out[9]= 0.3201231459764202395239403961772816052031
```

The arb path at ν = -3/2, checked against H_{-3/2} = -J_{3/2}

```mathematica
In[10]:= N[StruveH[-3/2, 2], 20] - N[-BesselJ[3/2, 2], 20]
Out[10]= 0.*^-20
```

Large argument: the Y_ν + K_ν asymptotic regime

```mathematica
In[11]:= StruveH[0, 30.]
Out[11]= -0.0960984
```

Independent check of the previous line

```mathematica
In[12]:= NIntegrate[2/Pi Sin[30 Cos[t]], {t, 0, Pi/2}]
Out[12]= -0.0960984
```

Listable; a packed list runs the same kernel

```mathematica
In[13]:= StruveH[1, {0.5, 1., 2.}]
Out[13]= {0.0521737, 0.198457, 0.646764}
```

Complex z needs N: the machine kernel is real-only

```mathematica
In[14]:= N[StruveH[0, 1 + I], 20]
Out[14]= 0.76632279409297108721 + 0.48430418865998508485*I
```

## Algorithm

Mathilda -- the Struve function H_nu(z).

```text
  StruveH[nu, z]   H_nu(z) = (z/2)^(nu+1) (2/(Sqrt[Pi] Gamma[nu+3/2]))
                             1F2(1; 3/2, nu+3/2; -z^2/4)
```

Evaluation:

```text
  StruveH[nu, 0] = 0            for a real nu > -1 or nu = -3/2, -5/2, ...
                                (exact for an exact 0); ComplexInfinity for
                                the other nu < -1 (struve_at_zero_value)
  machine precision, real nu    the shared double kernels sf_machine_struve_h
                                (real z) / sf_struve_nd (complex z), bit for
                                bit with NDArray / Compile[]
  anything else numeric         arb's regularized 1F2 (flint_num_struveh),
                                demoted to machine numbers for machine input;
                                the unregularized 1F2 template only without FLINT
  exact half-odd-integer nu     elementary closed form (sh_half_integer)
  exact integer nu = -n < 0     (-1)^n H_n(z) + a Laurent polynomial
                                (struve_negative_integer_order)
  everything else               stays symbolic (return NULL)
```

The 1F2 identity is also the reduction used by the half-line Mellin transform (reduce_to_hypergeometric in integrate_ramanujan.c), so Integrate[x^(s-1) StruveH[0, a x], {x,0,Infinity}] closes through rec_pfq.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_struveh` first returns the exact `0` when z is the integer 0 and ν is real with ν > −1. It then numericizes only when some argument is inexact and both are numeric quantities. The output precision is the smallest inexact bit count among the arguments.

- **Above 53 bits**, `flint_num_struveh` evaluates `(z/2)^(ν+1) · acb_hypgeom_pfq(1; 3/2, ν+3/2; −z²/4, regularized)` in arb. The regularized 1F2 absorbs the `1/Γ(ν+3/2)` pole, so every complex ν works. The starting working precision includes a cancellation allowance of about 1.45·|z| + 8 bits. The `nb_should_retry` / `nb_emit_bits` ladder doubles the precision until the ball radius certifies the requested digits.
- **At machine precision** with real ν and z, `sf_machine_struve_h` runs two regimes. Each returns a value together with a predicted relative error:
  - `struve_series`, the convergent 1F2 series. Its error estimate is the measured cancellation `max|term|/|sum| · ε`.
  - `struve_asymp`, which computes `Y_ν + K_ν` from two optimally truncated divergent series. Its error estimate is the size of the smallest omitted term.

  The kernel keeps the regime with the smaller predicted error and declines when even that one exceeds `STRUVE_ACCEPT = 1e-7`. A declined real z is retried through an expression template built on `HypergeometricPFQ`.

**Data structures.** The machine path works only on scalar doubles and keeps nothing between calls. The arb path uses `acb_t` balls for ν, z and the result, plus `acb_struct` parameter arrays for the 1F2. In `src/ndkernels.c`, `NDK_BIN2(StruveH, sf_machine_struve_h)` and `REG_B` register the same kernel for packed lists and `NDArray`, and `Compile[]` lowers it at scalar and rank-1 shapes. Every surface calls the same function, so the results are bit-identical.

**Complexity / limits.** The series costs O(|z|) terms, with a cap of 8000. The asymptotic regime stops at its least term, at most 400 terms. The two error curves cross near z ≈ 12–24 for small ν, and there the double result is only good to about 1e-9 absolute. There is no complex machine kernel, so a machine complex z stays unevaluated; an exact complex z under `N` works through arb. There is no `D` rule. One defect: at a non-positive half-integer ν (where Γ(ν+3/2) has a pole), the machine fallback template returns an unevaluated `0.0 HypergeometricPFQ[...]` instead of a number. The arb path gets these values right.

- Exact value: `StruveH[nu, 0] = 0` for a real ν > −1, and for
  ν = −3/2, −5/2, … (the leading series term has `1/Γ(ν+3/2) = 0`;
  `H_{−(n+½)} = (−1)ⁿ J_{n+½}`); `StruveH[-1, 0] = 2/Pi`; `ComplexInfinity` for
  every other real ν < −1. An inexact zero gives an inexact result
  (`StruveH[-5/2, 0.] = 0.`, which stayed unevaluated with `Power::infy`
  messages; `StruveH[-3/2, 0]` gave `Indeterminate`; `StruveH[-2.3, 0.] =
  ComplexInfinity`).
- **Half-odd-integer order → elementary** (any exact or symbolic `z`), as the
  reference reduces it: `H_{−(n+½)}(z) = (−1)ⁿ J_{n+½}(z)` and
  `H_{n+½}(z) = Y_{n+½}(z) + (1/π) Σ_{j=0}^n Γ(j+½)(z/2)^(n−2j−½)/(n−j)!`
  (DLMF 11.4.4/11.4.5), with the half-integer Bessel functions written out in
  their spherical (Hankel-sum) form, so the cost is linear in n and no Bessel
  rewrite is involved: `StruveH[1/2, x] = Sqrt[2]/(Sqrt[Pi] Sqrt[x]) -
  (Sqrt[2] Cos[x])/(Sqrt[Pi] Sqrt[x])`, `StruveH[1/2, 2] = 1/Sqrt[Pi] -
  Cos[2]/Sqrt[Pi]`; `StruveH[101/2, x]` in 6 ms. Other rational orders stay
  symbolic.
- **Negative integer order → order +n plus a Laurent polynomial.** At ν = −n
  the series has no Gamma pole, and re-indexing its terms k ≥ n by k → k + n
  gives (−1)ⁿ times the series of H_n, so
  `H_{−n}(z) = (−1)ⁿ H_n(z) + Σ_{k=0}^{n−1} (−1)^k (z/2)^(2k−n+1)/(Γ(k+3/2) Γ(k−n+3/2))`:
  `StruveH[-1, x] = 2/Pi - StruveH[1, x]`,
  `StruveH[-2, x] = -2/(Pi x) - (2 x)/(3 Pi) + StruveH[2, x]`,
  `StruveH[-1, 0] = 2/Pi`.
- **Derivative.** `D[StruveH[ν, z], z] = ((z/2)^ν/(√π Γ(ν+3/2)) + H_{ν−1}(z) −
  H_{ν+1}(z))/2`; the ν-derivative is the inert `Derivative[1, 0][StruveH]`.
  At ν = 0 the neighbour H_{−1} reduces and the ½ cancels:
  `D[StruveH[0, x], x] = 2/Pi - StruveH[1, x]`.
  `D[StruveL[ν, z], z]` gets the analogue `((z/2)^ν/(√π Γ(ν+3/2)) + L_{ν−1}(z) +
  L_{ν+1}(z))/2` (see StruveL below).
- **Arbitrary precision** (`N[StruveH[ν, z], p]` with an exact or MPFR argument):
  the rigorous FLINT/arb kernel `H_ν(z) = (z/2)^(ν+1) · ₁F̃₂(1; 3/2, ν+3/2; −z²/4)`
  (the *regularized* ₁F₂, so it is entire in ν — no pole to dodge — and valid for
  all ν over the whole complex plane). The working precision carries the
  series' actual cancellation allowance, ~1.44·(|z| − |Im z|) bits (the terms
  peak near e^|z|, H_ν is of size e^|Im z|), so a large |z| is resolved without
  blind doubling; the ball ladder renders only correct digits. For a large |z|
  anywhere off the positive real axis the argument is reflected into Re z ≥ 0
  (DLMF 11.4.16, the cut taken from above) and `Y_ν` plus the asymptotic `K_ν`
  answers, with the remainder bounded by `|t_l| / cos(arg(z)/2)^(2l+1)` (the
  Laplace integral rotated onto the ray arg t = −arg(z)/2):
  `StruveH[0., 1.*^7 I]` never finished and now takes 0.4 ms,
  `N[StruveH[3/10, -10^5], 30]` 0.13 ms. The arb ladders run abort-protected
  and poll the `TimeConstrained` deadline between rungs, so a timeout no longer
  unwinds through arb (that leaked 44 MB over 12 timeouts). Example:
  `N[StruveH[1, 13/10], 50] = 0.32012314597642023952394039617728160520311127053816`
  (matches mpmath).
- **Machine precision**: a `double` kernel shared bit for bit by the scalar
  path, packed arrays / `NDArray` and `Compile[]` (scalar and rank-1, real and
  complex), choosing by predicted error among the convergent ₁F₂-form series
  (in double, and in double-double where the double series has cancelled by up
  to 1e14 — z ≲ 30 at a small order, and the ν ≈ z band), `Y_ν + K_ν` with `Y_ν`
  from the Bessel kernel and `K_ν` from its asymptotic series (DLMF 11.6.1,
  only after l ≥ ν − ½ terms, where its remainder bound holds) or from its
  Laplace integral (DLMF 11.5.2) by 24-point Gauss–Legendre panels. Within a
  few ulp of mpmath on the same doubles wherever H is not near a zero; near a
  zero (and where `H_ν = Y_ν`, at ν = −(n+½)) the error is that of the Bessel
  kernel's `Y_ν`, a few eps of the envelope. The kernel used to accept a
  predicted 1e-7 in the band z ≈ 8–50 (`StruveH[0., 20.]` was 4.7e6 ulp off,
  `StruveH[10., 35.]` 2.6e7, `StruveH[50., 50.]` 7.9e3); over the 588-point
  review grid the worst case went from 2.6e7 ulp to 106 ulp (a near-zero
  `Y_ν`), and 122 points above 8 ulp to 18. A real `z < 0` at an integer order
  uses `H_n(−x) = (−1)^(n+1) H_n(x)`; `Γ(ν + 3/2)` is corrected for the
  rounding of `ν + 3/2` (that alone was 30 ulp at ν = −20.3).
  **Complex z** (real order): reflection into Re z ≥ 0 and the same three
  regimes in `(re, im)` doubles (the Laplace integral on the ray of z for
  |arg z| ≤ π/3), with a first-order real-axis expansion for a z within 1e-8 of
  the axis; `StruveH[0.3, 2. + 3. I] = 4.29287 + 1.2765 I`. A real `z < 0` at a
  non-integer order gives the complex value from above
  (`StruveH[-3/2, -2.] = 0. + 0.491294 I`). A complex element costs 4 µs (it was
  35 µs through arb). Only where no regime is within 1e-14 (ν ≳ 170, a value
  past the double range) does the arb kernel answer at 53 bits.
- **Large real z** (audit StruveH#1): the `Y_ν + K_ν` sum now stops once its terms
  are below half an ulp (it ran into an `inf · 0` NaN past z ≈ 10^3 and declined,
  sending `StruveH[0, 1.*^8]` to a 1.4·10^8-bit series), the phase is taken from
  `sin z`, `cos z` of the exact double (not a rounded `z − c`), and arbitrary
  precision at large real z uses `Y_ν` plus the `K_ν` series with its DLMF 11.6(i)
  remainder bound; machine results are within 3 ulp of `BesselY + K` at 40 digits
  up to z = 10^300.
- Mellin transform: `∫₀^∞ x^(s-1) StruveH[0, a x] dx =
  π 2^(s-1) a^(-s)/(Cos(πs/2) Γ(1−s/2)²)`, closed by `Method -> "Mellin"` through
  the ₁F₂ reduction.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [TimeConstrained](../../time-and-date/TimeConstrained/), [NDArray](../../linear-algebra/NDArray/)

- DLMF §11.2.1 — the power series H_ν(z) = (z/2)^(ν+1) Σ (−1)^k (z/2)^(2k)/(Γ(k+3/2) Γ(k+ν+3/2)).
- DLMF §11.6.1 — the large-argument asymptotic expansion of K_ν = H_ν − Y_ν; DLMF §10.17.4 — the Hankel asymptotic expansion of Y_ν.
- Source: [`src/special_functions/struveh.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/struveh.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_facpoly.c`](https://github.com/stblake/mathilda/blob/main/tests/test_facpoly.c)
- Tests: [`tests/test_hrep.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hrep.c)

## Notes & additional examples

### Notes

- `Listable`, `NumericFunction`, `Protected`. Exact input is never rewritten: `StruveH[1/2, x]` stays as it is.
- The only exact value is `StruveH[nu, 0] = 0` for a real ν > −1.
- Machine-precision real input runs `sf_machine_struve_h`: the convergent 1F2 series, or for large z the `Y_ν + K_ν` asymptotic, whichever predicts the smaller error. The same kernel backs packed lists, `NDArray` and `Compile[]` (scalar and rank-1), so all of them agree bit for bit. Between about z = 17 and z = 24 (small ν) the double answer is good to about 1e-9 absolute; `N[..., p]` gives full precision there.
- With precision above machine (`N[StruveH[ν, z], p]`, or an MPFR argument) the value comes from FLINT/arb as `(z/2)^(ν+1) · 1F2~(1; 3/2, ν+3/2; −z²/4)`, using the regularized 1F2, so it holds for any complex ν and z.
- A machine complex argument (`StruveH[0, 1. + I]`) stays unevaluated. Use `N` on exact input to get a complex value.
- No derivative rule exists yet: `D[StruveH[n, x], x]` returns an inert `Derivative[0, 1][StruveH][n, x]`, so `Series` at a regular point yields only `Derivative` coefficients.
- See also: `BesselJ`, `BesselY`, `HypergeometricPFQ`.
