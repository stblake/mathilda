# Surd

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Surd[x, n]`**

gives the real-valued n-th root of a real x: Sign\[x\] Abs\[x\]^(1/n) for odd n, x^(1/n) for even n and x \>= 0.

<details>
<summary>Notes</summary>

Exact x gives an exact root (Surd\[-8, 3\] = -2, Surd\[-2, 3\] = -2^(1/3)); machine and arbitrary-precision x evaluate numerically. An even root of a negative x is Indeterminate (Surd::noneg), n = 0 is Indeterminate (Surd::indet), a non-real x (Surd::preal) or non-integer n (Surd::int) stays unevaluated. Listable, NumericFunction.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The real fifth root of a negative number

```mathematica
In[1]:= Surd[-32, 5]
Out[1]= -2
```

A negative non-perfect power

```mathematica
In[2]:= Surd[-2, 3]
Out[2]= -2^(1/3)
```

An even root of a non-negative number

```mathematica
In[3]:= Surd[16, 4]
Out[3]= 2
```

An even root of a negative number is Indeterminate

```mathematica
In[4]:= Surd[-16, 4]
Out[4]= Indeterminate
```

A machine-real list through the shared kernel

```mathematica
In[5]:= Surd[{-32., 243., 1024.}, 5]
Out[5]= {-2.0, 3.0, 4.0}
```

Arbitrary precision

```mathematica
In[6]:= N[Surd[-3, 7], 30]
Out[6]= -1.16993081275868688646297572551
```

A negative index gives the reciprocal root

```mathematica
In[7]:= Surd[8, -3]
Out[7]= 1/2
```

The derivative

```mathematica
In[8]:= D[Surd[x, 5], x]
Out[8]= 1/(5 Surd[x, 5]^4)
```

## Algorithm

Mathilda -- Surd[x, n], the real-valued n-th root of a real x.

```text
  Surd[x, n] = Sign[x] Abs[x]^(1/n)   for odd n,
             = x^(1/n)                for even n and x >= 0,
```

unlike x^(1/n), which is the principal (complex) root for x < 0. Each kind of argument takes the cheapest route:

```text
  machine x           -> sf_surd_r (sqrt / cbrt / pow + one Newton step), the
                         kernel the NDArray, packed and Compile surfaces share
  arbitrary precision -> Power on |x| at the input precision, sign restored
  exact x >= 0        -> Power[x, 1/n]          (Surd[8, 3] = 2)
  exact x < 0, odd n  -> -Power[-x, 1/n]        (Surd[-2, 3] = -2^(1/3))
  symbolic x          -> stays unevaluated
```

Messages, as in the reference:

```text
  Surd::int    n is not an integer          (call stays unevaluated)
  Surd::noneg  even root of a negative x    (Indeterminate)
  Surd::indet  n == 0                       (Indeterminate)
  Surd::preal  x is a non-real number       (call stays unevaluated)
```

Deliberate difference: a machine real n with an integer value (Surd[8., 3.]) is accepted as that integer. The reference rejects it with Surd::int, but the packed / NDArray kernel receives every operand as a double and cannot tell 3 from 3., and the scalar path must agree with it.

CubeRoot[x] is Surd[x, 3] under its own name (the reference rewrites a symbolic CubeRoot[x] to Surd[x, 3]): machine x takes the same sf_surd_r kernel, registered as CubeRoot's own unary NDArray / packed / Compile kernel; everything else is Surd[x, 3]; a non-real number is CubeRoot::preal.

Attributes: Listable, NumericFunction, Protected (both heads).

## Implementation notes

**Algorithm.** `builtin_surd` computes the real n-th root: `Sign[x] Abs[x]^(1/n)` for odd `n`, and `x^(1/n)` for even `n` with `x >= 0`. The index must be an exact integer, or a machine real with an integer value. A non-integer numeric index emits `Surd::int` and leaves the call unevaluated, and `n = 0` emits `Surd::indet` and returns `Indeterminate`. A machine `x` goes to `sf_surd_r`, which uses `sqrt`, `cbrt`, or `pow` followed by one Newton step on `r^k = a` to recover the ulp that `pow` loses to the rounded exponent `1/k`. `sf_surd_r` is the kernel the NDArray, packed and `Compile[]` surfaces share. Arbitrary precision applies `Power` to `|x|` at the input precision and restores the sign. Exact `x >= 0` becomes `Power[x, 1/n]`, and exact `x < 0` with odd `n` becomes `-Power[-x, 1/n]`. An even root of a negative number emits `Surd::noneg` and returns `Indeterminate`. A non-real number emits `Surd::preal`. `±Infinity` is handled explicitly, and a negative index gives `0` there.

**Data structures.** `int64_t` index and `double` values on the machine path, and `Expr` trees for the exact forms. The sign is decided by `surd_sign`.

**Complexity / limits.** `O(1)` on the machine path. A machine real index is accepted because the buffer kernel sees every operand as a `double` and cannot distinguish `3` from `3.`, and the scalar path must agree with it. All messages route through `mth_message`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/), [N](../../arithmetic/N/), [Power](../../arithmetic/Power/), [NIntegrate](../../numerical-calculus/NIntegrate/)

- Source: [`src/special_functions/surd.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/surd.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_cuberoot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cuberoot.c)
- Tests: [`tests/test_flint_bridge.c`](https://github.com/stblake/mathilda/blob/main/tests/test_flint_bridge.c)

## Notes & additional examples

### Notes

- `Surd[x, n]` is the real n-th root: Sign[x] Abs[x]^(1/n) for odd n, and x^(1/n) for even n with x ≥ 0.
- Messages: `Surd::noneg` for an even root of a negative number (the result is `Indeterminate`), `Surd::indet` for n = 0, `Surd::int` for a non-integer index (the call stays unevaluated), and `Surd::preal` for a non-real x.
- A machine real index with an integer value (`Surd[-8., 3.]`) is accepted, so the scalar result matches the packed and `NDArray` kernels, which see every operand as a double.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `CubeRoot`, `Power`.
