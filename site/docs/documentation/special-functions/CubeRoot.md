# CubeRoot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CubeRoot[x]`**

gives the real-valued cube root of a real x, the same as Surd\[x, 3\]: CubeRoot\[-8\] = -2, CubeRoot\[-2\] = -2^(1/3), CubeRoot\[-2.\] = -1.25992...

<details>
<summary>Notes</summary>

A symbolic x gives Surd\[x, 3\]; a non-real number emits CubeRoot::preal and stays unevaluated. Machine, packed, NDArray and Compile\[\] share one kernel. Listable, NumericFunction.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The real cube root of a negative perfect cube

```mathematica
In[1]:= CubeRoot[-27]
Out[1]= -3
```

A negative non-cube keeps a real form

```mathematica
In[2]:= CubeRoot[-2]
Out[2]= -2^(1/3)
```

A symbolic argument becomes Surd[x, 3]

```mathematica
In[3]:= CubeRoot[x]
Out[3]= Surd[x, 3]
```

A machine-real list through the shared cbrt kernel

```mathematica
In[4]:= CubeRoot[{-8., -1., 0., 27., 1.*^300}]
Out[4]= {-2.0, -1.0, 0.0, 3.0, 1.0*^100}
```

Arbitrary precision

```mathematica
In[5]:= N[CubeRoot[-2], 30]
Out[5]= -1.25992104989487316476721060728
```

Unlike the principal power, the result is real

```mathematica
In[6]:= CubeRoot[-8] == (-8)^(1/3)
Out[6]= False
```

The derivative is written with Surd

```mathematica
In[7]:= D[CubeRoot[x], x]
Out[7]= 1/(3 Surd[x, 3]^2)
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

**Algorithm.** `builtin_cuberoot` is `Surd[x, 3]` under its own name. A machine real `x` goes straight to `sf_cuberoot_r`, which is `sf_surd_r(x, 3)`, that is, libm `cbrt` on `|x|` with the sign restored. That kernel is registered as `CubeRoot`'s own unary NDArray, packed and `Compile[]` kernel. A non-real number (`Complex`, or a numeric quantity whose sign is non-real) emits `CubeRoot::preal` and stays unevaluated. Everything else re-evaluates as `Surd[x, 3]`. An exact perfect cube becomes an integer, a negative non-cube becomes `-Power[-x, 1/3]`, and a symbolic `x` becomes `Surd[x, 3]`.

**Data structures.** `double` on the machine path, and `Expr` trees otherwise.

**Complexity / limits.** `O(1)`. The result is always the real cube root, so it differs from `x^(1/3)`, which is the principal complex root for negative `x`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [Surd](../../special-functions/Surd/)

- Source: [`src/special_functions/surd.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/surd.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_cuberoot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cuberoot.c)
- Tests: [`tests/test_nsolve_bnp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nsolve_bnp.c)

## Notes & additional examples

### Notes

- `CubeRoot[x]` is the real cube root, the same as `Surd[x, 3]`. In contrast, `x^(1/3)` is the principal complex root for negative x.
- A non-real number (`CubeRoot[2 + I]`) emits `CubeRoot::preal` and stays unevaluated.
- Attributes: `Listable`, `NumericFunction`, `Protected`. Packed arrays, `NDArray` and `Compile[]` use the same `cbrt`-based kernel as the scalar path.
