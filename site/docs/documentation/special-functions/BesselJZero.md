# BesselJZero

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BesselJZero[n, k]`**

**`BesselJZero[n, k, x0]`**

The k-th positive zero of BesselJ\[n, x\], for a real order n \> -1 and a positive integer k; with x0, the k-th zero greater than x0. Evaluates when an argument is inexact (so N works); an exact call stays unevaluated. Machine values via McMahon's expansion or a sign-change scan plus Newton; arbitrary precision by Newton in arb.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= N[BesselJZero[0, 1]]
Out[1]= 2.40483

In[2]:= N[BesselJZero[0, 1], 40]
Out[2]= 2.404825557695772768621631879326454643124
```

The first three zeros of BesselJ[1, x]

```mathematica
In[3]:= N[BesselJZero[1, {1, 2, 3}]]
Out[3]= {3.83171, 7.01559, 10.1735}
```

It is a zero

```mathematica
In[4]:= BesselJ[1, N[BesselJZero[1, 2]]] // Chop
Out[4]= 0
```

For order 1/2 the function is a sine

```mathematica
In[5]:= {N[BesselJZero[1/2, 3]], 3. Pi}
Out[5]= {9.42478, 9.42478}
```

The first zero greater than 10

```mathematica
In[6]:= N[BesselJZero[0, 1, 10]]
Out[6]= 11.7915
```

```mathematica
In[7]:= N[BesselJZero[0, 10^6]]
Out[7]= 3.14159*^6
```

Exact calls stay symbolic

```mathematica
In[8]:= BesselJZero[2, 1]
Out[8]= BesselJZero[2, 1]
```

Ratio of the two lowest tones of a circular drum

```mathematica
In[9]:= N[BesselJZero[1, 1]/BesselJZero[0, 1]]
Out[9]= 1.59334
```

The product over all zeros gives the Bessel function back

```mathematica
In[10]:= Product[1 - x^2/BesselJZero[n, k]^2, {k, 1, Infinity}]
Out[10]= ConditionalExpression[2^n (1/x)^n BesselJ[n, x] Gamma[1 + n], n > -1]
```

Rayleigh's sum over the zeros tends to 1/4

```mathematica
In[11]:= {Sum[1/BesselJZero[0., k]^2, {k, 1, 1000}], 1/4.}
Out[11]= {0.249899, 0.25}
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

**Algorithm.** `builtin_besseljzero` calls `bz_builtin`. It evaluates only when an argument is inexact; an exact call stays symbolic. The machine routine `bz_zero_r` works in two steps:

1. Starting value. When `k > n + 20`, McMahon's asymptotic expansion is accurate enough. Otherwise the kernel steps along the axis in steps of 1/4, counts the sign changes of `J`, and bisects the interval that holds the `k`-th one.
2. Newton's method on the machine Bessel kernel.

Above machine precision `flint_num_bessel_j_zero` continues Newton's method on Arb values of the Bessel function until the requested digits are reached.

The form with `x0` counts zeros above `x0` and uses the machine routine only.

`Product` recognises `1 - x^2/BesselJZero[n, k]^2` over all `k` and returns the closed Bessel form.

**Data structures.** Doubles; Arb balls above machine precision. `Compile[]` lowers the two-argument call to the same routine.

**Complexity / limits.** Constant time in the McMahon range; otherwise the scan costs a number of Bessel evaluations proportional to the size of the zero. The limits are `-1 < n <= 10^4` and `k <= 10^12`. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [BesselJ](../../special-functions/BesselJ/), [BesselY](../../special-functions/BesselY/), [NDArray](../../linear-algebra/NDArray/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Product](../../calculus/Product/), [N](../../arithmetic/N/)

- NIST DLMF, §10.21 (zeros of Bessel functions; McMahon's expansion is 10.21.19).
- Source: [`src/special_functions/besseljzero.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/besseljzero.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_mixed_numericalize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mixed_numericalize.c)

## Notes & additional examples

### Notes

`BesselJZero[n, k]` is the `k`-th positive zero of `BesselJ[n, x]`. `BesselJZero[n, k, x0]` is the `k`-th zero greater than `x0`. A zero at the origin is not counted.

- An exact call stays symbolic; it is an exact name for the number. Use `N`, or an inexact argument, for the value.
- The order must be real and greater than -1, and `k` a positive integer.
- The three-argument form is evaluated at machine precision only.
- Zeros give the resonances of circular membranes and waveguides: a drum of radius `a` and wave speed `c` has the frequencies `c BesselJZero[n, k]/(2 Pi a)`.
- See also: `BesselJ`, `AiryAiZero`.
