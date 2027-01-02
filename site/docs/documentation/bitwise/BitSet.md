# BitSet

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitSet[n, k]`**

sets to 1 the bit corresponding to the coefficient of 2^k in the integer n, the bit k places from the right.

**`BitSet[n, k]`**

with k \< 0 or a non-integer argument is left unevaluated.

<details>
<summary>Notes</summary>

Integers are taken in two's complement with an unlimited number of digits: the result grows to the size it needs (BitSet\[42, 9\] is 554) and a negative n already has every high bit set (BitSet\[-1, 100\] is -1). BitSet threads over lists.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= IntegerDigits[42, 2]
Out[1]= {1, 0, 1, 0, 1, 0}

In[2]:= BitSet[42, 0]
Out[2]= 43

In[3]:= BitSet[42, 4]
Out[3]= 58

In[4]:= BitSet[42, 9]
Out[4]= 554

In[5]:= IntegerDigits[%, 2]
Out[5]= IntegerDigits[Out[-1], 2]

In[6]:= {BitSet[-5, 2], BitSet[0, 64], BitSet[42, -1]}
Out[6]= {-1, 18446744073709551616, BitSet[42, -1]}
```

### Applications (7)

42 + 2^9

```mathematica
In[7]:= BitSet[42, 9]
Out[7]= 554
```

The result grows past int64 into a bignum

```mathematica
In[8]:= BitSet[0, 64]
Out[8]= 18446744073709551616
```

A negative n already has its high bits set; a bignum can shrink back to int64

```mathematica
In[9]:= {BitSet[-1, 100], BitSet[-2^64, 63]}
Out[9]= {-1, -9223372036854775808}
```

Threads over a packed list

```mathematica
In[10]:= BitSet[Range[0, 5], 3]
Out[10]= {8, 9, 10, 11, 12, 13}
```

Or over the bit positions

```mathematica
In[11]:= BitSet[5, {0, 1, 2, 3}]
Out[11]= {5, 7, 5, 13}
```

A negative position is left unevaluated

```mathematica
In[12]:= BitSet[5, -1]
Out[12]= BitSet[5, -1]
```

Lowers in Compile[]

```mathematica
In[13]:= CompileDiagnostics[{{v, _Integer, 1}}, BitSet[v, 3]]
Out[13]= {"Compiled" -> True, "ResultType" -> "Array", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 3}
```

## Algorithm

bitset.c

BitSet[n, k] -- the integer n with the bit k places from the right (the coefficient of 2^k) set to 1. Integers are taken in two's complement with an unlimited number of digits, so a negative n already has every high bit on (BitSet[-1, 100] is -1), and a non-negative n grows to whatever size the bit needs (BitSet[42, 9] is 554, BitSet[0, 64] is 2^64). GMP's mpz_setbit has exactly that semantics for either sign.

Attributes Listable, Protected. The evaluator threads plain Lists before the builtin runs, so it only ever sees one (n, k) pair.

Everything else is left unevaluated SILENTLY, with no message, including the wrong argument count: k < 0, a bignum k, a non-integer n or k (2.5, x), BitSet[5], BitSet[5, 1, 2]. There are no symbolic rules (BitSet[BitSet[x, 1], 1] stays as it is).

Surfaces:

```text
  - packed / NDArray: the int64 binary kernel ndk_BitSet_ii and its
    whole-buffer twins in src/ndinteger.c answer before this builtin runs.
  - Compile[]: OP_BSET_I in src/compile/compile_emit_int.c.
```

All three, and the machine path below, call ndint_bitset_i64, so every surface agrees bit for bit; where it declines (a bignum answer) each surface falls back to this builtin's GMP path.

## Implementation notes

**Algorithm.** `builtin_bitset` sets the coefficient of `2^k` in `n` to 1. Integers are two's complement with unlimited width, so a negative `n` already has every high bit on (`BitSet[-1, 100]` is `-1`), and a non-negative `n` grows as far as the bit needs. It requires exactly two arguments, with `k` a non-negative machine integer and `n` an integer. Anything else, including `k < 0` and a wrong argument count, returns `NULL` silently. A machine `n` first tries the shared helper `ndint_bitset_i64` (`src/ndinteger.h`). When the answer would not fit in int64, for example bit 63 or above of a non-negative `n`, the helper declines and the builtin copies `n` into a fresh GMP node, applies `mpz_setbit`, and demotes the result with `expr_bigint_normalize`. Setting a bit of a negative bignum can bring it back into int64 range: `BitSet[-2^64, 63]` is `-2^63`.

**Data structures.** Scalars and int64 buffers. Packed and `NDArray` operands are handled before the builtin runs by `ndk_BitSet_ii` and its whole-buffer twins, which call the same helper.

**Complexity / limits.** O(1) on machine integers and O(limbs) on bignums. `bitset_k_representable` refuses a `k` beyond what an mpz can hold (`INT_MAX` limbs, or `ULONG_MAX` on LLP64) instead of letting GMP abort. `Compile[]` lowers the call to `OP_BSET_I`. There are no symbolic rules.

- `Listable`, `Protected`. Integers are taken in two's complement with an
  unlimited number of digits. The result grows to whatever size the bit needs
  (`BitSet[42, 9]` is `554`, `BitSet[0, 64]` is `2^64`). A negative `n`
  already has every high bit set (`BitSet[-5, 1]` is `-5`, `BitSet[-1, 100]` is
  `-1`). Threads over lists in either or both arguments (`BitSet[3, {0, 1, 5}]`
  is `{3, 3, 35}`). Lists of unequal length emit `Thread::tdlen`.
- Exact at any size. Machine integers set the bit in int64 when the answer
  fits: k ≤ 62, or any k for a negative `n`. Everything else (a bignum `n`, or
  bit 63 and up of a non-negative `n`) goes through GMP's `mpz_setbit` into a
  fresh node, never touching the operand. A result that fits a machine
  integer is returned as one (`BitSet[-2^64, 63]` is `-2^63`).
- Left unevaluated **silently**, with no message: a negative `k`
  (`BitSet[42, -1]`), a bignum `k`, any non-integer argument (`BitSet[2.5, 1]`,
  `BitSet[5, 1.]`, `BitSet[x, 1]`), and the wrong argument count (`BitSet[5]`,
  `BitSet[5, 1, 2]`). There are no symbolic rules:
  `BitSet[BitSet[x, 1], 1]` stays as it is.
- **Packed / NDArray**: an exact int64 binary kernel in `src/ndinteger.c`,
  through the machine helper `ndint_bitset_i64`, on the `AWARE` and `INT64_OK`
  lists. It has three whole-buffer arms:
  - a buffer of `n` with a scalar `k`: one OR with a constant mask;
  - a scalar `n` with a buffer of `k`;
  - two buffers.

  The last two are branch-free, with per-element shifts. On x86-64 they are
  also compiled for AVX2 (`vpsllvq`) and chosen once at start-up from the
  CPU's feature bits. Baseline SSE2 has no per-lane shift. A packed array stays
  packed and a visible `NDArray` gives a visible `NDArray`. An element with no
  int64 answer (bit 63 of a non-negative `n`, a negative `k`) abandons the
  buffer, and the List path answers exactly; nothing is ever truncated
  (`BitSet[Range[3], 63]` gives bignums). At 10^5 elements, against the NumPy
  equivalents:
  - `BitSet[v, 5]`: 0.049–0.054 ms vs `bitwise_or(v, 1 << 5)`
    0.046–0.051 ms, level.
  - `BitSet[7, kv]`: 0.061–0.069 ms vs `bitwise_or(7, left_shift(1, kv))`
    0.091–0.105 ms.
  - `BitSet[v, kv]`: 0.074–0.088 ms vs 0.117–0.129 ms.

  At 10^7 elements, `BitSet[v, kv]` takes 26 ms vs 45 ms. `BitSet[v, 5]` takes
  21 ms vs 20 ms; both are bound by memory bandwidth.
- **Compile[]**: `OP_BSET_I`, through the same `ndint_bitset_i64`. It bails
  to the interpreter where there is no int64 answer, so the bignum or the
  unevaluated form comes back exactly as uncompiled. It lowers at scalar
  shape and at array shape (array `n`, array `k`, or both), and
  `CompileDiagnostics` reports `Compiled -> True` for each. Auto-compilation
  follows. Scalar, List, packed, `NDArray` and compiled results agree bit for
  bit.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/)

- Source: [`src/bitwise/bitset.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitset.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)

## Notes & additional examples

### Notes

- Bit `k` is the coefficient of `2^k`, counted from 0 at the right.
- Attributes: `Listable`, `Protected`.
- A negative or bignum `k`, a non-integer argument, or a wrong argument count leaves
  the call unevaluated with no message.
- The scalar, packed, `NDArray` and `Compile[]` paths share `ndint_bitset_i64`. When the
  answer needs a bignum, each falls back to GMP.
- See also: `BitClear`, `BitGet`, `BitOr`.
