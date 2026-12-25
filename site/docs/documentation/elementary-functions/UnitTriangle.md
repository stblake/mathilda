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

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= NIntegrate[UnitTriangle[x] Cos[x], {x, -2, 2}]
Out[1]= 0.919395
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

**See also:** [HeavisideLambda](../../elementary-functions/HeavisideLambda/), [HeavisidePi](../../elementary-functions/HeavisidePi/), [UnitBox](../../elementary-functions/UnitBox/), [Orderless](../../expression-information/Orderless/), [NumericQ](../../expression-information/NumericQ/), [N](../../arithmetic/N/), [NIntegrate](../../numerical-calculus/NIntegrate/), [Ramp](../../elementary-functions/Ramp/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_integrate_symmetry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_symmetry.c)
- Tests: [`tests/test_nint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_unitbox.c`](https://github.com/stblake/mathilda/blob/main/tests/test_unitbox.c)
