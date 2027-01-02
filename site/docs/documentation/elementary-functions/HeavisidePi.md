# HeavisidePi

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HeavisidePi[x]`**

gives the box distribution: 1 for Abs\[x\] \< 1/2 and 0 for Abs\[x\] \> 1/2. At the jump points x = -1/2 and x = 1/2 it has no value and is left unevaluated (UnitBox is the closed box that is 1 there).

**`HeavisidePi[x1, x2, ...]`**

gives the product of HeavisidePi\[xi\].

<details>
<summary>Notes</summary>

The result is the exact Integer 0 or 1. Listable, NumericFunction, Orderless.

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
In[2]:= HeavisidePi[{-1, 0, 1/4, 0.6}]
Out[2]= {0, 1, 1, 0}
```

No value at the jump, unlike UnitBox

```mathematica
In[3]:= {HeavisidePi[1/2], UnitBox[1/2]}
Out[3]= {HeavisidePi[1/2], 1}
```

Several arguments give the indicator of a box

```mathematica
In[4]:= HeavisidePi[1/4, 1/3]
Out[4]= 1
```

Zero as soon as one argument is outside

```mathematica
In[5]:= HeavisidePi[1/2, 2]
Out[5]= 0
```

Unit area

```mathematica
In[6]:= Integrate[HeavisidePi[x], {x, -Infinity, Infinity}]
Out[6]= 1
```

Variance of the uniform distribution

```mathematica
In[7]:= Integrate[x^2 HeavisidePi[x], {x, -Infinity, Infinity}]
Out[7]= 1/12
```

Scaling the argument widens the box

```mathematica
In[8]:= Integrate[HeavisidePi[x/2] Exp[x], {x, -Infinity, Infinity}]
Out[8]= 2 Sinh[1]
```

Its Fourier integral

```mathematica
In[9]:= Integrate[HeavisidePi[x] Cos[w x], {x, -1, 1}]
Out[9]= (2 Sin[1/2 w])/w
```

The convolution with itself is a triangle

```mathematica
In[10]:= Integrate[HeavisidePi[t] HeavisidePi[1/3 - t], {t, -Infinity, Infinity}]
Out[10]= 2/3
```

```mathematica
In[11]:= HeavisideLambda[1/3]
Out[11]= 2/3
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

**Algorithm.** `builtin_heavisidepi` compares the absolute value of each argument with `1/2`:

- Machine numbers use the helper `heavisidepi_machine_r`. It returns 1 inside the open box and 0 outside, and declines exactly at the edge.
- Exact and arbitrary-precision real numbers, and exact real constants, are compared exactly.
- An argument at the edge, or a symbolic one, stays. A factor known to be 0 makes the whole product 0, and factors known to be 1 are dropped.

The result is an exact integer, also for machine input.

**Data structures.** Plain doubles on the machine path; the helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering. `Integrate` rewrites the head as a difference of two `UnitStep` functions. That is allowed because the two edge points do not change an integral.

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

**See also:** [UnitTriangle](../../elementary-functions/UnitTriangle/), [HeavisideLambda](../../elementary-functions/HeavisideLambda/), [UnitBox](../../elementary-functions/UnitBox/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [NumericQ](../../expression-information/NumericQ/)

- Source: [`src/piecewise.c`](https://github.com/stblake/mathilda/blob/main/src/piecewise.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_integrate_symmetry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_symmetry.c)
- Tests: [`tests/test_nint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint.c)
- Tests: [`tests/test_unitbox.c`](https://github.com/stblake/mathilda/blob/main/tests/test_unitbox.c)

## Notes & additional examples

### Notes

`HeavisidePi[x]` is the box function: 1 for `Abs[x] < 1/2` and 0 for `Abs[x] > 1/2`. `HeavisidePi[x1, x2, ...]` is the product of the one-dimensional values.

- At `x = 1/2` and `x = -1/2` it has no value and stays unevaluated. It is meant as a generalised function, for which the value at a single point has no meaning. Use `UnitBox` if a value is needed there.
- Its Fourier integral is `2 Sin[w/2]/w`.
- The derivative is not evaluated.
- See also: `UnitBox`, `HeavisideLambda`, `HeavisideTheta`.
