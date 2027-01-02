# BitClear

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitClear[n, k]`**

sets to 0 the bit corresponding to the coefficient of 2^k in the integer n, the bit k places from the right.

**`BitClear[n, k]`**

with k \< 0 or a non-integer argument is left unevaluated.

<details>
<summary>Notes</summary>

Integers are taken in two's complement with an unlimited number of digits: a non-negative n already has every high bit clear (BitClear\[5, 100\] is 5), and clearing a high bit of a negative n subtracts 2^k (BitClear\[-1, 64\] is -1 - 2^64). BitClear threads over lists.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= BitClear[255, 0]
Out[1]= 254

In[2]:= BitClear[255, {0, 7}]
Out[2]= {254, 127}

In[3]:= {BitClear[-1, 0], BitClear[5, 100], BitClear[2^70 + 5, 70]}
Out[3]= {-2, 5, 5}

In[4]:= BitClear[-1, 64]
Out[4]= -18446744073709551617

In[5]:= BitClear[5, -1]
Out[5]= BitClear[5, -1]
```

### Applications (6)

1111 -> 1011

```mathematica
In[6]:= BitClear[15, 2]
Out[6]= 11
```

A non-negative integer has no high bits to clear

```mathematica
In[7]:= BitClear[5, 100]
Out[7]= 5
```

Clearing a bit of a negative integer subtracts 2^k, growing it past int64

```mathematica
In[8]:= {BitClear[-1, 0], BitClear[-1, 64]}
Out[8]= {-2, -18446744073709551617}
```

A bignum demotes to a machine integer

```mathematica
In[9]:= BitClear[2^70 + 1, 70]
Out[9]= 1
```

Rounds each element of a packed list down to even

```mathematica
In[10]:= BitClear[Range[8], 0]
Out[10]= {0, 2, 2, 4, 4, 6, 6, 8}
```

Lowers in Compile[]

```mathematica
In[11]:= CompileDiagnostics[{{n, _Integer}}, BitClear[n, 3]]
Out[11]= {"Compiled" -> True, "ResultType" -> "Integer", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 3}
```

## Algorithm

bitclear.c

BitClear[n, k] -- the integer n with the bit k places from the right (the coefficient of 2^k) set to 0. Integers are taken in two's complement with an unlimited number of digits, so a non-negative n already has every high bit off (BitClear[5, 100] is 5), and clearing a high bit of a negative n subtracts 2^k, growing it to whatever size the bit needs (BitClear[-1, 0] is -2, BitClear[-1, 64] is -1 - 2^64). GMP's mpz_clrbit has exactly that semantics for either sign.

Attributes Listable, Protected. The evaluator threads plain Lists before the builtin runs, so it only ever sees one (n, k) pair.

Everything else is left unevaluated SILENTLY, with no message, including the wrong argument count: k < 0, a bignum k, a non-integer n or k (2.5, x), BitClear[5], BitClear[5, 1, 2] -- the same contract as BitSet and BitGet. There are no symbolic rules.

Surfaces:

```text
  - packed / NDArray: the int64 binary kernel ndk_BitClear_ii and its
    whole-buffer twins in src/ndinteger.c answer before this builtin runs.
  - Compile[]: OP_BCLR_I in src/compile/compile_emit_int.c.
```

All three, and the machine path below, call ndint_bitclear_i64, so every surface agrees bit for bit; where it declines (a bignum answer) each surface falls back to this builtin's GMP path.

## Implementation notes

**Algorithm.** `builtin_bitclear` sets the coefficient of `2^k` in `n` to 0. It uses the same two's-complement model as `BitSet`, with unlimited width. A non-negative `n` already has every high bit off, so `BitClear[5, 100]` is `5`. Clearing a high bit of a negative `n` subtracts `2^k`: `BitClear[-1, 64]` is `-1 - 2^64`. It requires exactly two arguments, with `k` a non-negative machine integer. Other input returns `NULL` silently. A machine `n` goes through `ndint_bitclear_i64`. When that declines, the bignum path copies `n` and applies `mpz_clrbit`. A non-negative bignum with no bit at position `k` (`k ≥ mpz_sizeinbase(n, 2)`) is returned as is, with no copy. `expr_bigint_normalize` demotes a result that fits, so `BitClear[2^63, 63]` is `0`.

**Data structures.** Scalars and int64 buffers. Packed and `NDArray` operands are handled by `ndk_BitClear_ii` and its whole-buffer twins in `src/ndinteger.c`, which call the same helper.

**Complexity / limits.** O(1) on machine integers and O(limbs) on bignums. `bitclear_k_representable` refuses a position that GMP cannot represent. `Compile[]` lowers the call to `OP_BCLR_I`. There are no symbolic rules.

- `Listable`, `Protected`. Integers are taken in two's complement with an
  unlimited number of digits. A non-negative `n` already has every high bit
  clear (`BitClear[5, 100]` is `5`). Clearing a high bit of a negative `n`
  subtracts `2^k`, so the result grows to whatever size the bit needs
  (`BitClear[-1, 0]` is `-2`, `BitClear[-1, 64]` is `-1 - 2^64`). Threads over
  lists in either or both arguments (`BitClear[7, {0, 1}]` is `{6, 5}`). Lists
  of unequal length emit `Thread::tdlen`.
- Exact at any size. Machine integers clear the bit in int64 when the answer
  fits: k ≤ 62, or any k for a non-negative `n`. Everything else (a bignum `n`,
  or bit 63 and up of a negative `n`) goes through GMP's `mpz_clrbit` into a
  fresh node, never touching the operand. A result that fits a machine integer
  is returned as one (`BitClear[2^63, 63]` is `0`).
- Left unevaluated **silently**, with no message, exactly as `BitSet` and
  `BitGet`: a negative `k` (`BitClear[5, -1]`), a bignum `k`, any non-integer
  argument (`BitClear[2.5, 1]`, `BitClear[x, 1]`), and the wrong argument count
  (`BitClear[5]`). There are no symbolic rules.
- **Packed / NDArray**: an exact int64 binary kernel in `src/ndinteger.c`,
  through the machine helper `ndint_bitclear_i64`, on the `AWARE` and
  `INT64_OK` lists. Its whole-buffer arms mirror `BitSet`'s: a buffer of `n`
  with a scalar `k` is one AND with a constant mask; a scalar `n` with a buffer
  of `k`, and two buffers, are branch-free per-element shifts, with the same
  run-time AVX2 clone on x86-64. An element with no int64 answer (bit 63 and up
  of a negative `n`, a negative `k`) abandons the buffer and the List path
  answers exactly; nothing is truncated.
- **Compile[]**: `OP_BCLR_I`, through the same `ndint_bitclear_i64`. It bails
  to the interpreter where there is no int64 answer, so the bignum or the
  unevaluated form comes back exactly as uncompiled. It lowers at scalar and at
  array shape, and `CompileDiagnostics` reports `Compiled -> True` for each.
  Scalar, List, packed, `NDArray` and compiled results agree bit for bit.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [BitSet](../../bitwise/BitSet/), [BitGet](../../bitwise/BitGet/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/bitwise/bitclear.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitclear.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)

## Notes & additional examples

### Notes

- Attributes: `Listable`, `Protected`.
- Negative integers are two's complement with unlimited width, so clearing a high bit of
  a negative integer makes it larger in magnitude.
- A negative or bignum `k`, a non-integer argument, or a wrong argument count leaves
  the call unevaluated with no message, as for `BitSet` and `BitGet`.
- The scalar, packed, `NDArray` and `Compile[]` paths share `ndint_bitclear_i64`.
- See also: `BitSet`, `BitGet`, `BitAnd`.
