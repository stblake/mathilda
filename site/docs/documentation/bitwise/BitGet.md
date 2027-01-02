# BitGet

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitGet[n, k]`**

gets the bit corresponding to the coefficient of 2^k in the integer n, the bit k places from the right, as 0 or 1.

**`BitGet[n, k]`**

with k \< 0 or a non-integer argument is left unevaluated.

<details>
<summary>Notes</summary>

Integers are taken in two's complement with an unlimited number of digits, so every high bit of a negative n is 1 (BitGet\[-1, 100\] is 1). BitGet threads over lists.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= IntegerDigits[42, 2]
Out[1]= {1, 0, 1, 0, 1, 0}

In[2]:= BitGet[42, 0]
Out[2]= 0

In[3]:= BitGet[42, 3]
Out[3]= 1

In[4]:= BitGet[Range[30, 60], 3]
Out[4]= {1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1}

In[5]:= {BitGet[-1, 100], BitGet[-2^100, 99], BitGet[42, -1]}
Out[5]= {1, 0, BitGet[42, -1]}
```

### Applications (6)

The binary digits of 42 = 101010, least significant first

```mathematica
In[6]:= BitGet[42, Range[0, 6]]
Out[6]= {0, 1, 0, 1, 0, 1, 0}
```

Two's complement: every high bit of a negative integer is 1

```mathematica
In[7]:= {BitGet[-1, 100], BitGet[-42, 3]}
Out[7]= {1, 0}
```

Reads a bignum in place

```mathematica
In[8]:= BitGet[2^100, 100]
Out[8]= 1
```

Threads over a packed list

```mathematica
In[9]:= BitGet[Range[8], 1]
Out[9]= {0, 1, 1, 0, 0, 1, 1, 0}
```

A negative position is left unevaluated

```mathematica
In[10]:= BitGet[5, -1]
Out[10]= BitGet[5, -1]
```

Lowers in Compile[] at array shape

```mathematica
In[11]:= CompileDiagnostics[{{v, _Integer, 1}}, BitGet[v, 3]]
Out[11]= {"Compiled" -> True, "ResultType" -> "Array", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 3}
```

## Algorithm

bitget.c

BitGet[n, k] -- the bit of the integer n k places from the right (the coefficient of 2^k), as 0 or 1. Integers are taken in two's complement with an unlimited number of digits, so every bit of a negative n above its magnitude is 1 (BitGet[-1, 100] is 1, BitGet[-42, 3] is 0). GMP's mpz_tstbit has exactly that semantics for either sign.

Attributes Listable, Protected. The evaluator threads plain Lists before the builtin runs, so it only ever sees one (n, k) pair.

Everything else is left unevaluated SILENTLY, with no message, including the wrong argument count: k < 0, a bignum k, a non-integer n or k (2.5, x), BitGet[5], BitGet[5, 1, 2]. There are no symbolic rules (BitGet[BitSet[x, 1], 1] stays as it is).

The answer is always 0 or 1, so unlike BitSet there is no bignum result and no allocation beyond the returned integer.

Surfaces:

```text
  - packed / NDArray: the int64 binary kernel ndk_BitGet_ii and its
    whole-buffer twins in src/ndinteger.c answer before this builtin runs.
  - Compile[]: OP_BGET_I in src/compile/compile_emit_int.c.
```

All three, and the machine path below, call ndint_bitget_i64, so every surface agrees bit for bit; it declines only for k < 0, where every surface leaves BitGet unevaluated.

## Implementation notes

**Algorithm.** `builtin_bitget` returns the coefficient of `2^k` in `n` as 0 or 1. Integers are two's complement with unlimited width, so every bit of a negative `n` above its magnitude is 1 (`BitGet[-1, 100]` is `1`). It requires exactly two arguments, with `k` a non-negative machine integer. A machine `n` calls `ndint_bitget_i64`. A bignum `n` reads the bit in place with GMP's `mpz_tstbit`, which uses the same two's-complement semantics. A `k` larger than `ULONG_MAX` lies above every limb, so the answer there is the sign bit.

**Data structures.** None beyond the returned integer. The answer is always 0 or 1, so nothing is allocated for bignums. Packed and `NDArray` operands are handled by `ndk_BitGet_ii` and its whole-buffer twins, which call the same helper.

**Complexity / limits.** O(1) for every operand size. `Compile[]` lowers the call to `OP_BGET_I` at scalar and array shapes. A negative or bignum `k`, a non-integer argument, or a wrong argument count leaves the call unevaluated silently. There are no symbolic rules: `BitGet[BitSet[x, 1], 1]` stays as it is.

- `Listable`, `Protected`. Integers are taken in two's complement with an
  unlimited number of digits. Every bit of a negative `n` above its magnitude
  is 1 (`BitGet[-1, 100]` is `1`, `BitGet[-42, 3]` is `0`), and bits above a
  non-negative `n` are 0 (`BitGet[42, 1000]` is `0`). Threads over lists in
  either or both arguments (`BitGet[5, {0, 1, 2, 3}]` is `{1, 0, 1, 0}`).
  Lists of unequal length emit `Thread::tdlen`.
- Exact at any size, and the answer is always the machine integer 0 or 1.
  Machine integers are read with a shift and a mask. The shift count is
  clamped to 63, which is exact because bit 63 is the sign bit and every
  higher bit equals it. A bignum `n` is read in place by GMP's `mpz_tstbit`,
  with no allocation and the operand untouched.
- Left unevaluated **silently**, with no message: a negative `k`
  (`BitGet[42, -1]`), a bignum `k`, any non-integer argument (`BitGet[2.5, 1]`,
  `BitGet[5, 1.]`, `BitGet[x, 1]`), and the wrong argument count (`BitGet[5]`,
  `BitGet[5, 1, 2]`). There are no symbolic rules:
  `BitGet[BitSet[x, 1], 1]` stays as it is.
- **Packed / NDArray**: an exact int64 binary kernel in `src/ndinteger.c`,
  through the machine helper `ndint_bitget_i64`, on the `AWARE` and `INT64_OK`
  lists. It has three whole-buffer arms:
  - a buffer of `n` with a scalar `k`: one constant shift and mask;
  - a scalar `n` with a buffer of `k`;
  - two buffers.

  The last two are branch-free, with per-element shifts. On x86-64 they get
  the same AVX2 clone (`vpsrlvq`) as BitSet, chosen once at start-up. Because
  any `k >= 0` has an int64 answer, the only decline is a negative `k`; those
  elements stay unevaluated and the others answer (`BitGet[Range[3], {0, -1,
  2}]` is `{1, BitGet[2, -1], 0}`). A packed array stays packed and a visible
  `NDArray` gives a visible `NDArray`. Against NumPy's `(v >> k) & 1` on
  random int64 data (x86-64, Mathilda mean time vs NumPy best of 3):

  | n    | `BitGet[v, 3]`   | `BitGet[7, kv]`  | `BitGet[v, kv]`  |
  |------|------------------|------------------|------------------|
  | 10^5 | 0.037 vs 0.056 ms | 0.044 vs 0.060 ms | 0.055 vs 0.067 ms |
  | 10^7 | 18.1 vs 23.6 ms  | 15.8 vs 23.8 ms  | 19.9 vs 27.5 ms  |
- **Compile[]**: `OP_BGET_I`, through the same `ndint_bitget_i64`. It bails
  to the interpreter only for a negative `k`, which then comes back
  unevaluated exactly as uncompiled. It lowers at scalar shape and at array
  shape (array `n`, array `k`, or both), and `CompileDiagnostics` reports
  `Compiled -> True` for each. Auto-compilation follows. Scalar, List, packed,
  `NDArray` and compiled results agree bit for bit.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/)

- Source: [`src/bitwise/bitget.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitget.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)

## Notes & additional examples

### Notes

- Bit `k` is the coefficient of `2^k`. The answer is always `0` or `1`.
- Attributes: `Listable`, `Protected`.
- A negative or bignum `k`, a non-integer argument, or a wrong argument count leaves
  the call unevaluated with no message.
- The scalar, packed, `NDArray` and `Compile[]` paths share `ndint_bitget_i64`.
- See also: `BitSet`, `BitClear`, `IntegerDigits`, `BitLength`.
