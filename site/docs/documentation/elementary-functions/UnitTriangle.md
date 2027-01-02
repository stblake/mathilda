# UnitTriangle

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`UnitTriangle[x]`**

gives the triangle pulse Max\[0, 1 - Abs\[x\]\]: 1 at 0, falling linearly to 0 at x = -1 and x = 1, and 0 outside.

**`UnitTriangle[x1, x2, ...]`**

gives the product of UnitTriangle\[xi\].

**`UnitTriangle[0.25]`**

is 0.75). Non-real or undecidable arguments are left

<details>
<summary>Notes</summary>

The value carries the argument's exactness (UnitTriangle\[1/2\] is 1/2, unevaluated. Listable, NumericFunction, Orderless.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= NIntegrate[UnitTriangle[x] Cos[x], {x, -2, 2}]
Out[1]= 0.919395
```

### Applications (10)

```mathematica
In[2]:= UnitTriangle[{-2, -1/2, 0, 1/4, 1}]
Out[2]= {0, 1/2, 1, 3/4, 0}

In[3]:= UnitTriangle[0.3]
Out[3]= 0.7
```

Several arguments give a product

```mathematica
In[4]:= UnitTriangle[1/2, 1/4]
Out[4]= 3/8
```

Symbolic arguments stay

```mathematica
In[5]:= UnitTriangle[x]
Out[5]= UnitTriangle[x]
```

Unit area

```mathematica
In[6]:= Integrate[UnitTriangle[x], {x, -Infinity, Infinity}]
Out[6]= 1
```

```mathematica
In[7]:= Integrate[UnitTriangle[x]^2, {x, -Infinity, Infinity}]
Out[7]= 2/3

In[8]:= Integrate[UnitTriangle[x] Cos[x], {x, -1, 1}]
Out[8]= 2 - 2 Cos[1]
```

Exact constants are compared with 0 and 1

```mathematica
In[9]:= UnitTriangle[Pi/4]
Out[9]= 1 - 1/4 Pi
```

Linear interpolation of the data 1, 3, 2 at x = 3/2

```mathematica
In[10]:= {1, 3, 2} . Table[UnitTriangle[3/2 - k], {k, 0, 2}]
Out[10]= 5/2
```

The convolution of two unit boxes

```mathematica
In[11]:= Integrate[UnitBox[t] UnitBox[1/3 - t], {t, -Infinity, Infinity}] - UnitTriangle[1/3]
Out[11]= 0
```

## Options & behaviour

**Two-argument forms on every surface.** `UnitTriangle[x, y]`,
`HeavisideLambda[x, y]` and `HeavisidePi[x, y]` (the products of the
one-argument values) have binary kernels and `Compile[]` lowerings (HeavisidePi
through the narrowing `KERN2_RI` / `KERN2_II` opcodes). A machine-real call is
the product of the machine values, as the kernels compute it: `UnitTriangle[0.3,
1]` is `0.` (it was the exact 0 of the zero factor, which no buffer can carry)
`HeavisidePi[0.5, 2.]` is still 0 (a zero factor decides the product even when
another sits on a jump).

## Implementation notes

**Algorithm.** `builtin_unittriangle` handles each argument by type:

- Machine numbers use the helper `unittriangle_machine_r`, which returns `1 - |x|` inside `(-1, 1)` and 0 outside. With several machine arguments the product is formed in machine arithmetic.
- Exact and arbitrary-precision real numbers, and exact real constants such as `Pi/4`, are evaluated as `Ramp[1 - Abs[x]]`, so the sign is decided exactly.
- Symbolic arguments are left alone. If some arguments of a product are known and others not, a zero factor gives 0.

The function is even and the product does not depend on the order, so the head is `Orderless`.

**Data structures.** Plain doubles on the machine path. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering. `Integrate` rewrites the head as `Ramp[1 - Abs[x]]` before it splits the range at the corners.

**Complexity / limits.** Constant time per argument. Complex arguments are not evaluated. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.

- `Listable`, `NumericFunction`, `Orderless`, `Protected`: numeric at numeric
  arguments, so `NumericQ`, `N` and `NIntegrate` treat them as functions.
- `UnitTriangle` carries the argument's exactness (`UnitTriangle[1/2]` is
  `1/2`, `UnitTriangle[0.25]` is `0.75`); `HeavisidePi` is the exact Integer
  `0` or `1`.  Non-real and undecidable arguments are left unevaluated.
- **Fast paths.** One machine helper per function (`src/piecewise.c`) is the
  scalar path, the NDArray / packed kernel (`UnitTriangle` real-closed like
  `Ramp`; `HeavisidePi` narrowing like `UnitBox`, with an int64 arm) and the
  `Compile[]` lowering (scalar and rank-1).  `HeavisidePi`'s helper declines
  at `|x| == 1/2`: the packed array then answers on the List path, and a
  compiled call falls back to the interpreter (the generic narrowing opcode
  `OP_KERN_RI`), so every surface leaves that element unevaluated.
- `Integrate` rewrites them into `UnitStep` / `Ramp` / `Abs` (Piecewise
  method); `NIntegrate` splits at their kinks and jumps.

**Attributes:** `Listable`, `NumericFunction`, `Orderless`, `Protected`.

## References

**See also:** [HeavisideLambda](../../elementary-functions/HeavisideLambda/), [HeavisidePi](../../elementary-functions/HeavisidePi/), [UnitBox](../../elementary-functions/UnitBox/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [NumericQ](../../expression-information/NumericQ/)

- Source: [`src/piecewise.c`](https://github.com/stblake/mathilda/blob/main/src/piecewise.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_integrate_symmetry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_symmetry.c)
- Tests: [`tests/test_nint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_unitbox.c`](https://github.com/stblake/mathilda/blob/main/tests/test_unitbox.c)

## Notes & additional examples

### Notes

`UnitTriangle[x]` is `1 - Abs[x]` for `Abs[x] <= 1` and 0 elsewhere: a triangle of height 1 on the interval from -1 to 1. `UnitTriangle[x1, x2, ...]` is the product of the one-dimensional values.

- It is the "hat" function of linear interpolation and finite elements, and the Bartlett window of signal processing.
- It is continuous, but has corners at -1, 0 and 1. The derivative is not evaluated.
- `HeavisideLambda` has the same values.
- See also: `HeavisideLambda`, `UnitBox`, `Ramp`.
