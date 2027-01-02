# KelvinBer

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KelvinBer[z]`**

or KelvinBer\[nu, z\]

**`BesselJ[nu, x Exp[3 Pi I/4]]`**

for x \> 0, continued analytically (cut along the

<details>
<summary>Notes</summary>

The Kelvin function ber\_nu(z): KelvinBer\[nu, x\] + I KelvinBei\[nu, x\] = negative real axis). KelvinBer\[z\] = KelvinBer\[0, z\]; KelvinBer\[-n, z\] = (-1)^n KelvinBer\[n, z\]. Machine, arbitrary-precision and complex arguments; fast paths over packed arrays and in Compile\[\].

</details>

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= {KelvinBer[1.5], KelvinKei[0, 1.5]}
Out[1]= {0.921072, -0.331396}

In[2]:= N[KelvinKer[1/3, -2 + 3 I], 20]
Out[2]= -10.590697881271080898 - 4.8967786180864789817*I
```

### Applications (12)

```mathematica
In[3]:= KelvinBer[1.]
Out[3]= 0.984382
```

The definition, for real x

```mathematica
In[4]:= Re[BesselJ[0, 1. Exp[3 Pi I/4]]]
Out[4]= 0.984382
```

```mathematica
In[5]:= KelvinBer[0]
Out[5]= 1
```

One argument means order 0

```mathematica
In[6]:= KelvinBer[x]
Out[6]= KelvinBer[0, x]
```

Order 1

```mathematica
In[7]:= KelvinBer[1, 2.]
Out[7]= -0.997078
```

Negative integer orders are reflected

```mathematica
In[8]:= KelvinBer[-1, x]
Out[8]= -KelvinBer[1, x]
```

```mathematica
In[9]:= N[KelvinBer[2], 30]
Out[9]= 0.751734182713808228550998901231

In[10]:= KelvinBer[{0.5, 1., 5.}]
Out[10]= {0.999023, 0.984382, -6.23008}
```

Complex arguments

```mathematica
In[11]:= KelvinBer[1. + I]
Out[11]= 1.06261
```

```mathematica
In[12]:= D[KelvinBer[n, x], x]
Out[12]= (-KelvinBei[-1 + n, x] + KelvinBei[1 + n, x] - KelvinBer[-1 + n, x] + KelvinBer[1 + n, x])/(2 Sqrt[2])
```

The power series at x = 1

```mathematica
In[13]:= Sum[(-1)^k (1/2)^(4 k)/((2 k)!)^2, {k, 0, 5}] // N
Out[13]= 0.984382
```

The first zero

```mathematica
In[14]:= FindRoot[KelvinBer[x], {x, 2.8}]
Out[14]= {x -> 2.84892}
```

## Options & behaviour

A wrong argument count prints ::argt. At an inexact zero the kernels decline, the exact value at 0 is given at the zero's precision: KelvinBei[-2, 0.] = 0., KelvinKei[0, 0.`20] = -Pi/4 to 20 places, KelvinKei[1, 0.] = ComplexInfinity.

Series of KelvinKer[0, u] and KelvinKei[0, u] where u vanishes is the logarithmic series (DLMF 10.65.4): Series[KelvinKei[x], {x, 0, 2}] = -Pi/4 + (1/4 (1 - EulerGamma) + 1/4 (Log[2] - Log[x])) x^2 + O[x]^3.

## Implementation notes

**Algorithm.** `builtin_kelvinber` calls `kelvin`, which adds order 0 when it is missing. Machine numbers go to `sf_machine_kelvin`, which chooses between three methods:

- the ascending power series (`kv_ber_series`) for small arguments;
- the asymptotic Hankel sums (`kv_asymptotic`) for large ones;
- the Bessel function at the rotated argument `x Exp[3 Pi I/4]` (`kv_rotated`) in between.

Accuracy is measured against the modulus `|ber + I bei|`, because each part has zeros of its own. Where the error bound is not met the kernel declines, and Arb evaluates the definition at a higher working precision (`flint_num_kelvin`). The same routine gives arbitrary precision.

The exact rules are the values at `z = 0` (1 for order 0, 0 for other integer orders) and the reflection `ber(-n, z) = (-1)^n ber(n, z)`.

**Data structures.** Doubles in (re, im) pairs. The kernel computes the pair (`ber`, `bei`) or (`ker`, `kei`) together and returns one member. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

**Complexity / limits.** Constant time at machine precision for moderate orders. `D` in `z` gives a combination of `ber` and `bei` of orders `n - 1` and `n + 1`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

- **Exact values**: `head[-n, z] = (-1)^n head[n, z]` for an integer n
  (DLMF 10.61.6). At z = 0, exact or inexact, for any real numeric order (from
  the ascending series: a term (z/2)^(∓ν+2k) with a negative power diverges
  unless its phase factor vanishes, and two consecutive ones cannot):
  `KelvinBer[0, 0] = 1`, `KelvinBer[nu, 0] = 0` (ν > 0 or integer, and ν = −2/3),
  `KelvinBei[nu, 0] = 0` (ν ≥ 0 or integer, and ν = −4/3), `KelvinKer[0, 0] =
  Infinity`, `KelvinKer[±2, 0] = 1/2`, `KelvinKer[2/3, 0] = 0`, `KelvinKei[0, 0] =
  -Pi/4`, `KelvinKei[4/3, 0] = 0`, and `ComplexInfinity` otherwise
  (`KelvinBer[-1/2, 0]`, `KelvinKer[0.5, 0.]`, `KelvinKei[1, 0]`); the finite limits
  checked with mpmath at x = 10⁻⁶, 10⁻¹² (ber_{−2/3}(x) → 0, and ber_{−2} = ber_2
  is entire).
- **Derivative** (DLMF 10.63.1, halved and recombined): with R = ber|ker and
  I = bei|kei, `R'_ν = (R_{ν+1} − R_{ν−1} + I_{ν+1} − I_{ν−1})/(2√2)` and
  `I'_ν = (I_{ν+1} − I_{ν−1} − R_{ν+1} + R_{ν−1})/(2√2)`; so
  `D[KelvinBer[z], z] = (2 KelvinBei[1, z] + 2 KelvinBer[1, z])/(2 Sqrt[2])`.
- **Machine precision** (raw-`double`, shared bit for bit with packed /
  `NDArray` / `Compile[]`, including the unary order-0 kernels behind
  `KelvinBer[x]`), three regimes with their own error estimates: the ascending
  series component by component at small x (DLMF 10.61.3-4; ker/kei through
  `I_{±ν}` at a non-integer order and the logarithmic series at an integer one) —
  `KelvinKer[2., 0.01]` was 4.1e3 ulp off when taken as a part of the rotated `K_2`,
  ~2e4 in size; the complex Bessel J/K kernels of `sf_machine_bessel.c` at the
  rotated argument in the middle, with the rounding of `x/√2` corrected to first
  order by the Debye log-derivative (it moved the value by ~0.35·x ulp, ~1e3 ulp
  at a zero); and the Hankel expansion (DLMF 10.67.1-4) written in x with a
  double-double phase for x ≥ max(18, 0.55ν²) (`KelvinBer[0., 700.]` was 515 ulp).
  Errors are judged against the modulus `|ber + i bei|` (resp. `|ker + i kei|`)
  where the pair oscillates (x ≥ ~|ν|/2) and against the value below, where one
  of the pair can be orders smaller. On the review's 12 × 19 grid the worst case
  fell from 4.1e3 ulp to 549 (ber 1430 → 50, bei 1420 → 76, kei 1140 → 43), the
  large ones all at near-zeros of the value, ≤ 16 ulp of the modulus everywhere. No
  element declines over (0, 30] for the orders tested (KelvinKei[xs] declined one
  point near its zero at 26.1, which sent the whole buffer to the List path:
  0.9 → 0.09 µs per element). A negative x declines (except ber/bei at an integer
  order: `ber_n(−x) = (−1)^n ber_n(x)`) and is answered by arb
  (`KelvinBer[1/2, -2.] = 0. − 0.307238 I`).
- **Arbitrary precision / complex**: ber/bei from two regularized ₀F₁'s at
  ±i z²/4 times `(z/2)^ν`; ker/kei from `K_ν(z e^(±πi/4))` with the
  DLMF 10.34.2 continuation `K_ν(w e^(±πi)) = e^(∓νπi) K_ν(w) ∓ πi I_ν(w)` where
  a rotated argument crosses K's cut. The wrap includes the rays arg z = ±3π/4
  themselves and the rotation is exact (sums and differences of the exact parts
  of z times 1/√2), so on a ray the rotated argument is exactly real positive;
  with a strict test and a rotation by the ball `e^(iπ/4)` it straddled the cut
  there (`KelvinKer[0., -1.+1. I]` lost its imaginary part −2.89914,
  `KelvinKei[0., -0.001+0.001 I]` had the wrong sign, `KelvinKer[1., -1.+1. I]`
  stayed unevaluated). A real result (real ν, z > 0) is returned as a Real.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [KelvinBei](../../special-functions/KelvinBei/), [KelvinKer](../../special-functions/KelvinKer/), [KelvinKei](../../special-functions/KelvinKei/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/)

- NIST DLMF, §10.61 to §10.68 (Kelvin functions).
- Source: [`src/special_functions/kelvin.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/kelvin.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_hrep.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hrep.c)
- Tests: [`tests/test_struvel_anger_kelvin.c`](https://github.com/stblake/mathilda/blob/main/tests/test_struvel_anger_kelvin.c)

## Notes & additional examples

### Notes

`KelvinBer[n, z]` is the Kelvin function `ber_n(z)`, and `KelvinBer[z]` is `ber_0(z)`. For real `n` and real `x >= 0`, `ber_n(x) + I bei_n(x) = BesselJ[n, x Exp[3 Pi I/4]]`. Complex arguments use the analytic continuation of this real part, not the real part itself.

- These functions describe the skin effect: the alternating current density in a round wire of radius `a` is proportional to `ber(Sqrt[2] r/d) + I bei(Sqrt[2] r/d)`, with `d` the skin depth.
- It oscillates with an amplitude that grows like `Exp[x/Sqrt[2]]`.
- Exact nonzero arguments stay symbolic.
- See also: `KelvinBei`, `KelvinKer`, `KelvinKei`, `BesselJ`.
