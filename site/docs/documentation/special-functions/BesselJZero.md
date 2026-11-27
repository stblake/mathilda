# BesselJZero

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BesselJZero[n, k]`**

**`BesselJZero[n, k, x0]`**

The k-th positive zero of BesselJ\[n, x\], for a real order n \> -1 and a positive integer k; with x0, the k-th zero greater than x0. Evaluates when an argument is inexact (so N works); an exact call stays unevaluated. Machine values via McMahon's expansion or a sign-change scan plus Newton; arbitrary precision by Newton in arb.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

No numeric path yet -- stays symbolic

```mathematica
In[1]:= BesselJZero[0, 1]
Out[1]= BesselJZero[0, 1]
```

A bare, unevaluated head

```mathematica
In[2]:= Head[BesselJZero[n, k]]
Out[2]= BesselJZero
```

The Hadamard product it exists to name

```mathematica
In[3]:= Product[1 - x^2/BesselJZero[n, k]^2, {k, 1, Infinity}]
Out[3]= 2^n (1/x)^n BesselJ[n, x] Gamma[1 + n]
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

**Algorithm.** `builtin_besseljzero` is a **symbolic placeholder**: for every argument
it returns `NULL`, so `BesselJZero[n, k]` stays unevaluated. It carries no numeric
path yet. Its purpose is to be the canonical name for the `k`-th positive zero of
`BesselJ[n, x]` so that the infinite-product recogniser in the `Product` subsystem
(`Product\`BesselZero`) can match the Hadamard product

```
Product[1 - x^2/BesselJZero[n, k]^2, {k, 1, Infinity}]
    = Gamma[n + 1] (2/x)^n BesselJ[n, x].
```

A future numeric path could evaluate `BesselJZero[n, k]` for exact numeric `n` and
positive-integer `k` via McMahon asymptotics plus Newton refinement on `BesselJ`, as
the source header notes.

**Data structures.** None of its own — it is a bare `EXPR_FUNCTION` head that the
evaluator leaves intact. The product identity above is applied by the `Product` family,
not by `BesselJZero`.

**Complexity / limits.** `O(1)` (immediate decline). Attributes: `Listable`,
`NumericFunction`, `Protected`. No numeric evaluation is implemented, so even
`BesselJZero[0, 1]` remains symbolic; the symbol is useful today only as the product
index that produces the closed Bessel form.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [BesselJ](../../special-functions/BesselJ/), [BesselY](../../special-functions/BesselY/), [NDArray](../../linear-algebra/NDArray/), [Product](../../calculus/Product/), [N](../../arithmetic/N/), [Compile](../../control-flow/Compile/)

- Source: [`src/special_functions/besseljzero.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/besseljzero.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_mixed_numericalize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mixed_numericalize.c)

## Notes & additional examples

### Notes

`BesselJZero[n, k]` names the `k`-th positive zero of `BesselJ[n, x]`. It is currently
a **symbolic placeholder**: it carries no numeric evaluator, so every call — even
`BesselJZero[0, 1]` — stays unevaluated.

Its reason for existing today is the infinite-product recogniser in the `Product`
subsystem, which matches the canonical Hadamard product

```
Product[1 - x^2/BesselJZero[n, k]^2, {k, 1, Infinity}] = Gamma[1 + n] (2/x)^n BesselJ[n, x]
```

and so reproduces the closed Bessel form directly. `BesselJZero` is `Listable`,
`NumericFunction` and `Protected`.
