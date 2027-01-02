# Unitize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Unitize[x]`**

gives 0 when x is zero and 1 when x is any other number.

**`Unitize[x, dx]`**

gives 0 when Abs\[x\] \< dx and 1 otherwise; dx must be a positive real (Unitize::post otherwise).

**`Sqrt[2] - ...) is decided by an exact or certified numeric zero test;`**

<details>
<summary>Notes</summary>

The result is always the exact Integer 0 or 1, for exact, machine, arbitrary-precision and complex x alike. Closed-form numeric x (Pi, symbolic or undecidable x is left unevaluated. Unitize is Listable; a packed or NDArray argument maps to a packed Integer array.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Unitize[{0, 1/2, 2.5, 0., -0., 1 + I, 0. + 0. I}]
Out[1]= {0, 1, 1, 0, 0, 1, 0}

In[2]:= Unitize[0.001, 0.01]
Out[2]= 0

In[3]:= Unitize[{0.5, 2.}, 1]
Out[3]= {0, 1}

In[4]:= Unitize[Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]]
Out[4]= 0

In[5]:= Unitize[Pi, 4]
Out[5]= 0

In[6]:= Unitize[x]
Out[6]= Unitize[x]
```

### Applications (7)

Always the exact Integer 0 or 1

```mathematica
In[7]:= Unitize[{0, 1/2, 2.5, 0., -0., 1 + I, 0. + 0. I}]
Out[7]= {0, 1, 1, 0, 0, 1, 0}
```

The threshold form: 0 when Abs[x] < dx

```mathematica
In[8]:= Unitize[{0.001, 0.5, 2.}, 0.01]
Out[8]= {0, 1, 1}
```

A closed-form constant decided by the exact zero test

```mathematica
In[9]:= Unitize[Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]]
Out[9]= 0
```

Exact operands compare exactly

```mathematica
In[10]:= Unitize[Pi - 355/113, 1/10^6]
Out[10]= 0
```

A complex argument compares its modulus

```mathematica
In[11]:= Unitize[1 + I, 2]
Out[11]= 0
```

A packed real buffer maps to a packed integer buffer

```mathematica
In[12]:= v = Range[-1., 1., 0.25]; {Unitize[v], PackedArrayQ[Unitize[v]]}
Out[12]= {{1, 1, 1, 1, 0, 1, 1, 1, 1}, True}
```

Counts the nonzero entries

```mathematica
In[13]:= Total[Unitize[Range[-5, 5]]]
Out[13]= 10
```

## Implementation notes

**Algorithm.** `builtin_unitize` (`src/piecewise.c`) always answers with the exact Integer `0` or `1`.

- **One argument.** A machine Integer or Real goes straight to `unitize_machine_i` / `unitize_machine_r` (`x != 0`, so `-0.` is zero, and a NaN declines). Every other argument is classified by `unitize_zero_class`:
  - Any infinity is non-zero.
  - An exact or MPFR real is decided by its sign (`ustep_real_sign`).
  - A `Complex` is zero only when both parts are.
  - A closed-form numeric quantity such as `Sin[1]^2 + Cos[1]^2 - 1` goes to `zero_test_decide`, the exact-or-certified zero test that `Equal` uses.
  - An undecided case is left unevaluated.
- **Two arguments.** `unitize_threshold_class` first requires a certified positive real `dx` and issues `Unitize::post` for a non-positive one. Two machine numbers then use `unitize_machine_tol_i` / `_tol_r`. The integer form tests `x >= dx || x <= -dx`, so `-2^63` cannot overflow an `Abs`. Anything else evaluates `Abs[x] - dx` and reads its certified sign with `ustep_class`, falling back to the zero test for a tie (`Abs[x] == dx` gives `1`).

**Data structures.** The four `unitize_machine_*` helpers are both the scalar machine path and the narrowing buffer kernels `NDKU_Unitize` (real to int64, int64 to int64) and `NDKB_Unitize` (a broadcast threshold) in `src/ndkernels.c`. `Unitize` is on `INT64_OK` in `src/pack.c`, so a packed float64 or int64 buffer maps to a packed int64 buffer. A `SparseArray` threads its value buffer through the same kernel. `Compile[]` lowers `Unitize[x]` as `x != 0` (the modulus for a complex `x`) and `Unitize[x, dx]` as `Abs[x] >= dx` (`src/compile/compile_emit_mathfn.c`). A run-time threshold `<= 0` hands the call back to the interpreter.

**Complexity / limits.** One comparison per machine element. Exact symbolic constants cost one zero test, which may need certified numerics. An int64 buffer with a Real threshold, a complex buffer, a NaN, or a non-positive threshold declines the buffer path, and the element-wise List path answers.

- `Listable`, `Protected`.
- The result is **always the exact Integer** `0` or `1`, whatever the
  argument: Integer, Rational, Real, arbitrary-precision, Complex
  (`Unitize[1 + I]` is `1`, `Unitize[0. + 0. I]` is `0`), so
  `Unitize[{1., 0.}]` is `{1, 0}`. `-0.` and an arbitrary-precision zero
  are zero. `Infinity`, `-Infinity` and `ComplexInfinity` give `1`;
  `Indeterminate` is left unevaluated.
- **Closed-form numeric arguments** (`Pi`, `Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]`,
  `Sin[1]^2 + Cos[1]^2 - 1`) are decided by the same exact / certified-numeric
  zero test `Equal` uses on numeric constants (`zero_test_decide`); an
  undecided test leaves the call unevaluated. Symbolic arguments stay
  unevaluated.
- **Threshold form.** `dx` must be a positive real (exact, machine,
  arbitrary-precision, or a closed-form constant such as `Pi`); a numeric
  `dx <= 0` issues `Unitize::post` ("The threshold `dx` should be positive.")
  and leaves the call unevaluated, as do a symbolic, complex or infinite `dx`.
  Exact operands compare exactly (`Unitize[-3, 3]` is `1`,
  `Unitize[Pi - 355/113, 1/10^9]` is `1`); `x` complex compares its modulus
  (`Unitize[1 + I, 2]` is `0`). Wrong arity issues `Unitize::argt`.
- **Fast paths.** The machine arithmetic lives in four helpers in
  `src/piecewise.c` (`unitize_machine_r/_i/_tol_r/_tol_i`) that are at once the
  scalar builtin's machine path and the narrowing NDArray kernels (`NDKU_Unitize`
  real→int and int→int; `NDKB_Unitize` with a broadcast threshold), so a machine
  scalar, an unpacked List, a packed List, a visible `NDArray` and a
  `SparseArray` (whose value buffer threads through the same kernel) agree bit
  for bit. `Unitize` is on `INT64_OK` in `src/pack.c`: a packed float64 or int64
  buffer maps to a packed int64 buffer. An int64 buffer with a **Real**
  threshold, a complex buffer, a NaN, or a non-positive threshold declines and
  the List path answers (and issues `Unitize::post` per element).
- **Compile.** Lowers at scalar (`_Integer`, `_Real`, `_Complex`) and rank-1
  array shapes, typed Integer: `Unitize[x]` as `x != 0` (modulus for complex),
  `Unitize[x, dx]` as `Abs[x] >= dx` (`x >= dx || x <= -dx` for two machine
  integers, so `-2^63` cannot overflow an `Abs`), an array argument through the
  same narrowing kernels. A run-time threshold `<= 0` hands the call back to the
  interpreter (`OP_FAIL`), which issues `Unitize::post`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [Infinity](../../mathematical-constants/Infinity/), [Pi](../../mathematical-constants/Pi/), [Equal](../../comparisons/Equal/), [NDArray](../../linear-algebra/NDArray/), [SparseArray](../../data-structures/SparseArray/), [Abs](../../arithmetic/Abs/)

- Source: [`src/piecewise.c`](https://github.com/stblake/mathilda/blob/main/src/piecewise.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_unitize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_unitize.c)

## Notes & additional examples

### Notes

- The result is always the exact Integer `0` or `1`, whatever the precision of the argument. `-0.` and an arbitrary-precision zero count as zero, and every infinity gives `1`.
- A closed-form constant is decided by the same exact or certified-numeric zero test `Equal` uses. A symbolic argument, `Indeterminate`, or an undecided test leaves the call unevaluated.
- `Unitize[x, dx]` requires a positive real threshold. A non-positive numeric `dx` issues `Unitize::post` and leaves the call unevaluated. A complex `x` compares its modulus.
- Packed real and integer buffers map to packed integer buffers. `Compile[]` lowers both forms at scalar and array shapes, with result type Integer.
- Attributes: `Listable`, `Protected`.
