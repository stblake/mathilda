# KelvinKei

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KelvinKei[z]`**

or KelvinKei\[nu, z\]

**`Exp[-nu Pi I/2]`**

BesselK\[nu, x Exp\[Pi I/4\]\] for x \> 0, continued analytically

**`KelvinKei[-n, z] = (-1)^n KelvinKei[n, z]; KelvinKei[0, 0] = -Pi/4. Machine,`**

<details>
<summary>Notes</summary>

The Kelvin function kei\_nu(z): KelvinKer\[nu, x\] + I KelvinKei\[nu, x\] = (cut along the negative real axis). KelvinKei\[z\] = KelvinKei\[0, z\]; arbitrary-precision and complex arguments; fast paths over packed arrays and in Compile\[\].

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= {KelvinBer[1.5], KelvinKei[0, 1.5]}
Out[1]= {0.921072, -0.331396}

In[2]:= N[KelvinKer[1/3, -2 + 3 I], 20]
Out[2]= -10.590697881271080898 - 4.8967786180864789817*I
```

### Applications (11)

```mathematica
In[3]:= KelvinKei[1.]
Out[3]= -0.494995
```

The definition, for real x > 0

```mathematica
In[4]:= Im[BesselK[0, 1. Exp[Pi I/4]]]
Out[4]= -0.494995
```

Finite at the origin

```mathematica
In[5]:= KelvinKei[0]
Out[5]= -1/4 Pi
```

Order 1

```mathematica
In[6]:= KelvinKei[1, 2.]
Out[6]= 0.0800494
```

```mathematica
In[7]:= N[KelvinKei[2], 30]
Out[7]= -0.202400067764704288292051337440

In[8]:= KelvinKei[{0.5, 1., 5.}]
Out[8]= {-0.671582, -0.494995, 0.0111876}
```

Complex arguments

```mathematica
In[9]:= KelvinKei[1. + I]
Out[9]= -0.439143 + 0.390248*I
```

```mathematica
In[10]:= D[KelvinKei[x], x]
Out[10]= (2 KelvinKei[1, x] - 2 KelvinKer[1, x])/(2 Sqrt[2])
```

The first zero

```mathematica
In[11]:= FindRoot[KelvinKei[x], {x, 3.9}]
Out[11]= {x -> 3.91467}
```

The total weight that normalises a point load

```mathematica
In[12]:= NIntegrate[t KelvinKei[t], {t, 0, Infinity}]
Out[12]= -1.0
```

Deflection of a floating plate at distance r from a point load, relative to the centre

```mathematica
In[13]:= Table[KelvinKei[r]/KelvinKei[0.], {r, 0., 4., 1.}]
Out[13]= {1.0, 0.630247, 0.257704, 0.0650904, -0.00279909}
```

## Options & behaviour

A wrong argument count prints ::argt. At an inexact zero the kernels decline, the exact value at 0 is given at the zero's precision: KelvinBei[-2, 0.] = 0., KelvinKei[0, 0.`20] = -Pi/4 to 20 places, KelvinKei[1, 0.] = ComplexInfinity.

Series of KelvinKer[0, u] and KelvinKei[0, u] where u vanishes is the logarithmic series (DLMF 10.65.4): Series[KelvinKei[x], {x, 0, 2}] = -Pi/4 + (1/4 (1 - EulerGamma) + 1/4 (Log[2] - Log[x])) x^2 + O[x]^3.

## Implementation notes

**Algorithm.** `builtin_kelvinkei` calls `kelvin`, which adds order 0 when it is missing. Machine numbers go to `sf_machine_kelvin`, which chooses between three methods:

- the ascending series for small arguments, with the logarithmic form for integer order (`kv_ker_series_int`) and the reflection form for other orders (`kv_ker_series_frac`);
- the asymptotic Hankel sums (`kv_asymptotic`) for large ones;
- the Macdonald function at the rotated argument `x Exp[Pi I/4]` (`kv_rotated`) in between.

Accuracy is measured against the modulus `|ker + I kei|`, because each part has zeros of its own. Where the error bound is not met the kernel declines, and Arb evaluates the definition at a higher working precision (`flint_num_kelvin`). The same routine gives arbitrary precision.

The exact rules are the values at `z = 0` (`kelvin_at_zero`) and the reflection `kei(-n, z) = (-1)^n kei(n, z)`.

**Data structures.** Doubles in (re, im) pairs. The kernel computes the pair (`ber`, `bei`) or (`ker`, `kei`) together and returns one member. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

**Complexity / limits.** Constant time at machine precision for moderate orders. `D` in `z` gives a combination of `ker` and `kei` of orders `n - 1` and `n + 1`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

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

**See also:** [KelvinBer](../../special-functions/KelvinBer/), [KelvinBei](../../special-functions/KelvinBei/), [KelvinKer](../../special-functions/KelvinKer/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/)

- NIST DLMF, §10.61 to §10.68 (Kelvin functions).
- Source: [`src/special_functions/kelvin.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/kelvin.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_hrep.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hrep.c)
- Tests: [`tests/test_ndarray_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndarray_functions.c)

## Notes & additional examples

### Notes

`KelvinKei[n, z]` is the Kelvin function `kei_n(z)`, and `KelvinKei[z]` is `kei_0(z)`. For real `n` and real `x > 0`, `ker_n(x) + I kei_n(x) = Exp[-n Pi I/2] BesselK[n, x Exp[Pi I/4]]`.

- It is the shape of a thin elastic plate on a liquid or elastic foundation under a point load. In geophysics `-kei_0` gives the bending of the lithosphere under a seamount.
- `KelvinKei[0]` is `-Pi/4`. All other integer orders are singular at 0 and give `ComplexInfinity` there.
- It oscillates with an amplitude that decays like `Exp[-x/Sqrt[2]]`. The branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic.
- See also: `KelvinKer`, `KelvinBei`, `BesselK`.
