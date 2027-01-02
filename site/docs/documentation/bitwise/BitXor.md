# BitXor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitXor[n1, n2, ...]`**

gives the bitwise XOR of the integers ni: the integer whose binary representation has ones at positions where an odd number of the ni have ones.

<details>
<summary>Notes</summary>

Negative integers are taken in two's complement; integers of any size are exact. BitXor\[\] is 0. BitXor threads over lists. Identical arguments cancel in pairs (BitXor\[x, x\] is 0), integers combine (BitXor\[1, 2, x\] is BitXor\[3, x\]) and a -1 becomes BitNot (BitXor\[-1, x\] is BitNot\[x\]).

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= BitXor[61, 15]
Out[1]= 50

In[2]:= BitXor[3^100, 5^100]
Out[2]= 7888609052210118054116793203790437104101594041461795136781437785275168

In[3]:= BitXor[3333, 5555, 7777, 9999]
Out[3]= 8664

In[4]:= {BitXor[x, x, x], BitXor[1, 2, x], BitXor[-1, x], BitXor[y, x]}
Out[4]= {x, BitXor[3, x], BitNot[x], BitXor[x, y]}

In[5]:= Outer[BitXor, {1, 0}, {1, 0}]
Out[5]= {{0, 1}, {1, 0}}
```

### Applications (7)

1100 XOR 1010 = 0110

```mathematica
In[6]:= BitXor[12, 10]
Out[6]= 6
```

Two's complement: ...11010 XOR 011 = ...11001

```mathematica
In[7]:= BitXor[-6, 3]
Out[7]= -7
```

The shared high bit cancels and the result is a machine integer again

```mathematica
In[8]:= BitXor[2^70, 2^70 + 9]
Out[8]= 9
```

Threads over a packed list

```mathematica
In[9]:= BitXor[Range[6], 3]
Out[9]= {2, 1, 0, 7, 6, 5}
```

Identical arguments cancel in pairs

```mathematica
In[10]:= BitXor[x, x, y]
Out[10]= y
```

An odd number of -1 arguments is pulled out as BitNot

```mathematica
In[11]:= BitXor[1, -1, x]
Out[11]= BitNot[BitXor[1, x]]
```

Lowers in Compile[]

```mathematica
In[12]:= CompileDiagnostics[{{n, _Integer}}, BitXor[n, 6]]
Out[12]= {"Compiled" -> True, "ResultType" -> "Integer", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 3}
```

## Options & behaviour

**Diagnostics**. A concrete non-integer number that survives pair cancellation
(a Real, Rational or Complex) emits `BitXor::int`, naming its position, and the
call stays unevaluated. Symbolic arguments are silent. The message routes
through the message funnel, so `Quiet` and `Check` see it.

## Algorithm

bitxor.c

BitXor[n1, n2, ...] -- the bitwise XOR of the integers ni: the integer whose binary representation has a one wherever an odd number of the ni do. Negative integers are read in two's complement (GMP's mpz_xor has exactly that semantics, so bignums of either sign are exact).

Attributes Flat, Listable, OneIdentity, Orderless, Protected. By the time the builtin runs the evaluator has flattened nested BitXor, threaded over plain Lists and sorted the arguments canonically, so identical arguments are adjacent and integers lead.

Symbolic reduction, in this order (the order is observable -- see step 2):

```text
  1. identical arguments cancel in pairs (x^x = 0), numeric or not:
       BitXor[x, x, y] -> y,   BitXor[x, 2.5, 2.5] -> x
  2. an odd number of -1 arguments is pulled out as BitNot (x^-1 = ~x),
     BEFORE the integer constants are combined:
       BitXor[1, -1, x] -> BitNot[BitXor[1, x]]
  3. the remaining integers fold into one constant c; c == 0 is dropped and
     c == -1 is pulled out as BitNot too (BitXor[-2, 1, x] -> BitNot[x]);
     any other negative constant stays inline (BitXor[-5, x] is left alone).
  4. OneIdentity rebuild: nothing left -> 0 (or -1 under BitNot), one
     argument -> itself, otherwise BitXor[...].
```

A concrete non-integer number (2.5, 1/2, I) that survives pair cancellation is an error: BitXor::int names its position and the call stays unevaluated. Symbolic arguments are silent -- they may yet become integers, and they are what the cancellation rules act on. (A cancelled pair is never reported: BitXor[x, 2.5, 2.5] is x, because 2.5 ^ 2.5 is 0 whatever 2.5 means.)

Surfaces:

```text
  - packed / NDArray: the int64 binary kernel ndk_BitXor_ii (+ whole-buffer
    twin) in src/ndinteger.c handles the two-argument call before this
    builtin runs. The n-ary call (an array with several operands) is folded
    here, one buffer pass per operand, through the same kernel.
  - Compile[]: OP_BXOR_I, folded left in src/compile/compile_emit_int.c.
```

All three compute the same int64 `a ^ b` as the machine-integer path below, so every surface agrees bit for bit.

## Implementation notes

**Algorithm.** `builtin_bitxor` runs after the evaluator has flattened, threaded and sorted the arguments (`Flat`, `Listable`, `Orderless`), so identical arguments are adjacent and integers come first. The reduction runs in a fixed order. First, identical arguments cancel in pairs (`x ^ x = 0`), numeric or not. Second, an odd number of `-1` arguments is pulled out as `BitNot`, because `x ^ -1 = ~x`. This happens before the remaining constants are combined, so `BitXor[1, -1, x]` gives `BitNot[BitXor[1, x]]`. Third, the remaining integers fold into one constant with `^` on int64 and `mpz_xor` on bignums. A constant of `0` is dropped and `-1` is pulled out as `BitNot`. Finally, `OneIdentity` rebuilds the call: no arguments left gives `0`, or `-1` under `BitNot`. A concrete non-integer number that survives pair cancellation raises `BitXor::int` through `mth_message` and leaves the call unevaluated. Symbolic arguments stay silent.

**Data structures.** An int64 and GMP accumulator like the other n-ary bit operations. Packed and `NDArray` operands are int64 buffers handled by `ndk_BitXor_ii` in `src/ndinteger.c` for the two-argument call. A call with more operands is folded one buffer pass per operand through the same kernel.

**Complexity / limits.** The work is linear in operand size. `Compile[]` lowers the call to `OP_BXOR_I`, folded left in `src/compile/compile_emit_int.c`. Every surface computes the same int64 `a ^ b`. A cancelled pair is never reported, so `BitXor[x, 2.5, 2.5]` is `x`.

- `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. Takes any number
  of arguments; `BitXor[]` is `0` and `BitXor[n]` is `n`. Threads over lists
  (`BitXor[Range[120], 5]`, `BitXor[{1, 2}, 3, {4, 5}]`), including nested and
  empty ones (`BitXor[{}]` is `{}`).
- Negative integers are taken in two's complement (`BitXor[-2, -3]` is `3`).
  Integers of any size are exact: bignums go through GMP's `mpz_xor`, read in
  place and XORed straight into a presized result (no operand or result
  copies), and a result that fits in a machine integer is returned as one
  (`BitXor[2^70, 2^70 + 5]` is `5`).
- Automatic symbolic simplification, in this order:
  1. identical arguments cancel in pairs (`BitXor[x, x]` is `0`,
     `BitXor[x, y, x, y, x]` is `x`, `BitXor[x, 2.5, 2.5]` is `x`);
  2. an odd number of `-1` arguments is pulled out as `BitNot`
     (`BitXor[-1, x]` is `BitNot[x]`, `BitXor[1, -1, x]` is
     `BitNot[BitXor[1, x]]`);
  3. the remaining integers combine into one constant, dropped when it is `0`,
     pulled out as `BitNot` when it is `-1` (`BitXor[1, 2, x]` is
     `BitXor[3, x]`, `BitXor[-2, 1, x]` is `BitNot[x]`); any other negative
     constant stays inline (`BitXor[-5, x]`).

  `BitNot` appears only as an inert head.
- **Packed / NDArray**: an exact int64 kernel (`ndk_BitXor_ii`, plus
  vectorisable whole-buffer arms for array ⊕ scalar and array ⊕ array) in
  `src/ndinteger.c`, on the
  `AWARE` and `INT64_OK` lists. It handles array ⊕ scalar and array ⊕ array, and
  the n-ary form (`BitXor[v, w, 7]`, `BitXor[v, 1, 2]`) stays on the buffer, one
  pass per operand. A visible `NDArray` gives a visible `NDArray`. Operands that
  no int64 buffer can hold (a bignum, a symbol) take the exact List path.
- **Compile[]**: `OP_BXOR_I` (total, never bails), folded left for any arity.
  It lowers at scalar shape, array ⊕ scalar, array ⊕ array and the n-ary array
  form, and `CompileDiagnostics` reports `Compiled -> True` for each. Scalar,
  List, packed, `NDArray` and compiled results agree bit for bit, `INT64_MIN`
  included.

**Attributes:** `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [Listable](../../expression-information/Listable/), [OneIdentity](../../expression-information/OneIdentity/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [BitNot](../../bitwise/BitNot/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/)

- Source: [`src/bitwise/bitxor.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitxor.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_audit_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_bitwise.c)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_jit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jit.c)
- Tests: [`tests/test_numeric_tower_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_stress.c)

## Notes & additional examples

### Notes

- Attributes: `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. `BitXor[]` is `0`.
- Pairs cancel before constants combine, and a `-1` becomes `BitNot`. Any other
  negative constant stays in the call.
- A concrete non-integer such as `2.5` that survives cancellation raises `BitXor::int`
  and the call stays unevaluated. This differs from `BitAnd` and `BitOr`, which leave
  non-integers silently.
- The scalar, packed, `NDArray` and `Compile[]` paths agree bit for bit.
- See also: `BitAnd`, `BitOr`, `BitNot`.
