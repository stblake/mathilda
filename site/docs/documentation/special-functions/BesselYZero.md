# BesselYZero

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BesselYZero[n, k]`**

**`BesselYZero[n, k, x0]`**

The k-th positive zero of BesselY\[n, x\], for a real order n \>= 0 and a positive integer k; with x0, the k-th zero greater than x0. Evaluates when an argument is inexact (so N works); an exact call stays unevaluated. Machine values via McMahon's expansion or a sign-change scan plus Newton; arbitrary precision by Newton in arb.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= N[BesselYZero[0, 1]]
Out[1]= 0.893577

In[2]:= N[BesselYZero[1, 2], 30]
Out[2]= 5.42968104079413513277200519085
```

### Applications (6)

An exact call stays symbolic

```mathematica
In[3]:= BesselYZero[0, 1]
Out[3]= BesselYZero[0, 1]
```

The third zero of BesselY[1, x] to 30 digits

```mathematica
In[4]:= N[BesselYZero[1, 3], 30]
Out[4]= 8.59600586833116892642960618016
```

An inexact index list evaluates element-wise

```mathematica
In[5]:= BesselYZero[0, {1., 2., 3., 4.}]
Out[5]= {0.893577, 3.95768, 7.08605, 10.2223}
```

Order 1/2 has its zeros at multiples of Pi/2 shifted by Pi

```mathematica
In[6]:= BesselYZero[1/2, 2.]
Out[6]= 4.71239
```

With a third argument, the first zero greater than 10

```mathematica
In[7]:= BesselYZero[0, 1., 10.]
Out[7]= 10.2223
```

A check: BesselY vanishes at the computed zero

```mathematica
In[8]:= BesselY[0, N[BesselYZero[0, 2], 30]]
Out[8]= 4.27585760450337743175112827740*^-37
```

## Algorithm

besseljzero.c -- BesselJZero[n, k] and BesselYZero[n, k], the k-th positive zeros of BesselJ[n, x] and BesselY[n, x].

An exact call stays unevaluated -- which is also what lets the Hadamard- product recogniser (Product`BesselZero) match the canonical infinite product

```text
  Product[1 - x^2/BesselJZero[n,k]^2, {k,1,Inf}] = Gamma[n+1] (2/x)^n BesselJ[n,x].
```

With an inexact argument (and so under N, which hands it the integer-valued real k = 2.) it evaluates, for a real order n > -1 and a positive integer k:

```text
  machine      sf_bessel_j_zero_r / sf_bessel_y_zero_r, the kernels the
               NDArray / packed map and Compile[] share: McMahon's expansion
               (DLMF 10.21.19, beta = (k + n/2 - 1/4) pi for J and
               (k + n/2 - 3/4) pi for Y) when k is large against n,
               otherwise a sign-change scan from the origin (consecutive
               zeros are more than 2 apart, so a 1/4 step never skips one),
               then Newton on f / f', f' = (f_{n-1} - f_{n+1})/2
  arbitrary    the machine zero, refined by Newton in arb at the call's
               precision (flint_num_bessel_j_zero / _y_zero)
```

BesselYZero is defined here for a real order n >= 0 (every zero of Y_n then lies beyond n, DLMF 10.21(i)); the scan starts at max(n, 0.05), where Y_n is large and negative.

Memory contract: takes ownership of res but must not free it; returns NULL (leave unevaluated) or an owned result.

## Implementation notes

**Algorithm.** `builtin_besselyzero` calls `bz_builtin(res, 1)`. An exact call stays unevaluated. With an inexact argument (so `N` works), `bz_zero_r` computes the k-th zero of `Y_n`. When `k` is large relative to `n`, it uses McMahon's expansion with `beta = (k + n/2 - 3/4) pi`. Otherwise it scans for sign changes from `max(n, 0.05)` in steps of 1/4, which is safe because consecutive zeros are more than 2 apart. Either way, `bjz_newton` then polishes the estimate with Newton steps on `f/f'`, where `f' = (Y_{n-1} - Y_{n+1})/2`. Above 53 bits, `flint_num_bessel_y_zero` refines the machine zero by Newton iteration in arb at the call's precision. The three-argument form, `bz_builtin3`, finds the index of the first zero past `x0`, starting from McMahon's estimate and correcting it against the computed zeros.

**Data structures.** Raw `double`s. `bz_f` calls `sf_bessel_y_r` and, in the scalar builtin only, falls back to the evaluator in the transition region of large orders. The machine routine is the kernel shared by the packed/NDArray map and `Compile[]`.

**Complexity / limits.** A fixed number of Bessel evaluations per zero, plus the scan, which takes `O(k)` steps when McMahon's expansion is not used. Defined for a real order `n >= 0` and a positive integer `k`. The index must be at most `10^12` for the three-argument form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [N](../../arithmetic/N/), [BesselJZero](../../special-functions/BesselJZero/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/)

- NIST Digital Library of Mathematical Functions, §10.21 (zeros of Bessel functions), McMahon expansion 10.21.19.
- Source: [`src/special_functions/besseljzero.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/besseljzero.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

- `BesselYZero[n, k]` is the k-th positive zero of `BesselY[n, x]`, for real n ≥ 0 and positive integer k. `BesselYZero[n, k, x0]` is the k-th zero greater than x0.
- An exact call stays unevaluated, so `N` (or an inexact argument) is needed to get a number.
- Machine values come from McMahon's expansion or a sign-change scan, polished by Newton's method. Higher precision refines that zero with Newton's method in arb.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `BesselJZero`, `BesselY`.
