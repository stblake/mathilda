# HeavisideLambda

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HeavisideLambda[x]`**

gives the triangle distribution Max\[0, 1 - Abs\[x\]\], the same function as UnitTriangle (continuous, so it has a value everywhere).

**`HeavisideLambda[x1, x2, ...]`**

gives the product of HeavisideLambda\[xi\].

<details>
<summary>Notes</summary>

Listable, NumericFunction, Orderless.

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
In[2]:= HeavisideLambda[{-2, -1/2, 0, 0.25, 1}]
Out[2]= {0, 1/2, 1, 0.75, 0}
```

Several arguments give a product

```mathematica
In[3]:= HeavisideLambda[1/2, 1/4]
Out[3]= 3/8
```

Symbolic arguments stay

```mathematica
In[4]:= HeavisideLambda[x]
Out[4]= HeavisideLambda[x]
```

Unit area

```mathematica
In[5]:= Integrate[HeavisideLambda[x], {x, -Infinity, Infinity}]
Out[5]= 1
```

Its variance

```mathematica
In[6]:= Integrate[x^2 HeavisideLambda[x], {x, -Infinity, Infinity}]
Out[6]= 1/6
```

```mathematica
In[7]:= Integrate[HeavisideLambda[x] Cos[x], {x, -1, 1}]
Out[7]= 2 - 2 Cos[1]

In[8]:= Integrate[HeavisideLambda[x] DiracDelta[x - 1/3], {x, -Infinity, Infinity}]
Out[8]= 2/3
```

The same values as UnitTriangle

```mathematica
In[9]:= {HeavisideLambda[1/3], UnitTriangle[1/3]}
Out[9]= {2/3, 2/3}
```

Its Fourier integral, a squared sinc

```mathematica
In[10]:= Integrate[HeavisideLambda[x] Cos[w x], {x, -1, 1}]
Out[10]= (2 - 2 Cos[w])/w^2
```

The convolution of two boxes

```mathematica
In[11]:= Integrate[HeavisidePi[t] HeavisidePi[1/4 - t], {t, -Infinity, Infinity}] - HeavisideLambda[1/4]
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

**Algorithm.** `builtin_heavisidelambda` runs the same code as `UnitTriangle`, under its own name:

- Machine numbers use the helper `unittriangle_machine_r`, which returns `1 - |x|` inside `(-1, 1)` and 0 outside. With several machine arguments the product is formed in machine arithmetic.
- Exact and arbitrary-precision real numbers, and exact real constants, are evaluated as `Ramp[1 - Abs[x]]`, so the sign is decided exactly.
- Symbolic arguments are left alone.

The triangle is continuous. Its values as a generalised function and as an ordinary function agree at every point, and the two heads need no separate rules.

**Data structures.** Plain doubles on the machine path. The helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering. `Integrate` rewrites the head as `Ramp[1 - Abs[x]]` before it splits the range at the corners.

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

**See also:** [UnitTriangle](../../elementary-functions/UnitTriangle/), [HeavisidePi](../../elementary-functions/HeavisidePi/), [UnitBox](../../elementary-functions/UnitBox/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [NumericQ](../../expression-information/NumericQ/)

- Source: [`src/piecewise.c`](https://github.com/stblake/mathilda/blob/main/src/piecewise.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_integrate_symmetry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_symmetry.c)
- Tests: [`tests/test_nint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint.c)
- Tests: [`tests/test_unitbox.c`](https://github.com/stblake/mathilda/blob/main/tests/test_unitbox.c)

## Notes & additional examples

### Notes

`HeavisideLambda[x]` is the triangle function: `1 - Abs[x]` for `Abs[x] <= 1` and 0 elsewhere. `HeavisideLambda[x1, x2, ...]` is the product of the one-dimensional values.

- It is the convolution of `HeavisidePi` with itself, and it is meant for use with `DiracDelta` and `HeavisideTheta` in transforms.
- Its Fourier integral is `2 (1 - Cos[w])/w^2`.
- It is continuous, so it has a value everywhere, unlike `HeavisidePi` and `HeavisideTheta`. The derivative is not evaluated.
- See also: `UnitTriangle`, `HeavisidePi`, `HeavisideTheta`.
