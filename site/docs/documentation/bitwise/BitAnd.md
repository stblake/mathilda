# BitAnd

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitAnd[n1, n2, ...]`**

gives the bitwise AND of the integers ni: the integer whose binary representation has ones at positions where all of the ni have ones.

<details>
<summary>Notes</summary>

Negative integers are taken in two's complement; integers of any size are exact. BitAnd\[\] is -1. BitAnd threads over lists. Identical arguments collapse (BitAnd\[x, x\] is x), integers combine (BitAnd\[3, 5, x\] is BitAnd\[1, x\]), a 0 absorbs everything (BitAnd\[1, 2, x\] is 0) and a -1 is dropped (BitAnd\[-1, x\] is x).

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= BitAnd[61, 15]
Out[1]= 13

In[2]:= BitAnd[3^100, 5^100]
Out[2]= 503913279078601980753385379100266097026814443729

In[3]:= BitAnd[3333, 5555, 7777, 9999]
Out[3]= 1025

In[4]:= {BitAnd[x, y, y, x], BitAnd[3, 5, x], BitAnd[1, 2, x], BitAnd[-1, x]}
Out[4]= {BitAnd[x, y], BitAnd[1, x], 0, x}

In[5]:= Table[Sign[BitAnd[i, 2^2 + 2^3]], {i, 16}]
Out[5]= {0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0}
```

### Applications (7)

1100 AND 1010 = 1000

```mathematica
In[6]:= BitAnd[12, 10]
Out[6]= 8
```

Negative integers are read in two's complement: ...11010 AND 111 = 010

```mathematica
In[7]:= BitAnd[-6, 7]
Out[7]= 2
```

Bignums of either sign are exact; the mask clears only bit 70

```mathematica
In[8]:= BitAnd[2^100 + 5, -1 - 2^70]
Out[8]= 1267650600228229401496703205381
```

Threads over a packed list through the int64 kernel

```mathematica
In[9]:= BitAnd[Range[10], 6]
Out[9]= {0, 2, 2, 4, 4, 6, 6, 0, 0, 2}
```

The result stays packed

```mathematica
In[10]:= Developer`PackedArrayQ[BitAnd[Range[10], 6]]
Out[10]= True
```

Integers fold, duplicates collapse, -1 drops and 0 absorbs

```mathematica
In[11]:= {BitAnd[3, 5, x], BitAnd[x, y, y, -1], BitAnd[x, 0, y]}
Out[11]= {BitAnd[1, x], BitAnd[x, y], 0}
```

Lowers in Compile[] at array shape

```mathematica
In[12]:= CompileDiagnostics[{{v, _Integer, 1}}, BitAnd[v, 6]]
Out[12]= {"Compiled" -> True, "ResultType" -> "Array", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 3}
```

## Options & behaviour

**Diagnostics**. None. A non-integer number (a Real, Rational or Complex) is
left in the call silently, exactly as a symbol is (`BitAnd[2.5, 3]` stays
unevaluated and `Check` takes the value branch).

## Algorithm

bitand.c

BitAnd[n1, n2, ...] -- the bitwise AND of the integers ni: the integer whose binary representation has a one wherever every one of the ni does. Negative integers are read in two's complement (GMP's mpz_and has exactly that semantics, so bignums of either sign are exact).

Attributes Flat, Listable, OneIdentity, Orderless, Protected. By the time the builtin runs the evaluator has flattened nested BitAnd, threaded over plain Lists and sorted the arguments canonically, so identical arguments are adjacent.

Symbolic reduction (AND is idempotent, with identity -1 and absorbing 0):

```text
  1. identical arguments collapse to one (x & x = x), numeric or not:
       BitAnd[x, y, y, x] -> BitAnd[x, y],   BitAnd[2.5, 2.5] -> 2.5
  2. the integers fold into one constant c (BitAnd[3, 5, x] -> BitAnd[1, x]);
     c == 0 absorbs everything, symbols and non-integers included
     (BitAnd[1, 2, x] -> 0, BitAnd[0, 2.5] -> 0), and c == -1 is dropped
     (BitAnd[-1, x] -> x). Any other constant stays inline.
  3. OneIdentity rebuild: nothing left -> -1, one argument -> itself,
     otherwise BitAnd[...].
```

A non-integer number (2.5, 1/2, I) is NOT an error: it is left in the call exactly as a symbol is, silently (BitAnd[2.5, 3] stays unevaluated with no message). There is no complement rule: BitAnd[x, BitNot[x]] is left alone.

Surfaces:

```text
  - packed / NDArray: the int64 binary kernel ndk_BitAnd_ii (+ whole-buffer
    twins) in src/ndinteger.c handles the two-argument call before this
    builtin runs. The n-ary call (an array with several operands) is folded
    here, one buffer pass per operand, through the same kernel.
  - Compile[]: OP_BAND_I, folded left in src/compile/compile_emit_int.c.
```

All three compute the same int64 `a & b` as the machine-integer path below, so every surface agrees bit for bit.

## Implementation notes

**Algorithm.** `builtin_bitand` runs after the evaluator has applied the `Flat`, `Listable` and `Orderless` attributes, so nested calls are flattened, plain lists are threaded and identical arguments sit next to each other. With no arguments it returns the identity `-1`, and with one it returns that argument (`OneIdentity`). An all-integer call folds every operand into an `AndAcc` accumulator: machine operands are ANDed into an `int64_t` that starts at `-1`, and bignum operands are ANDed with GMP's `mpz_and` into one private result node. `aacc_fold` merges the two parts at the end, and `expr_bigint_normalize` demotes the answer to a machine integer when it fits. `mpz_and` reads negative numbers in two's complement, so operands of either sign are exact. A mixed or symbolic call makes one pass over the sorted arguments. Runs of identical non-integers collapse to one copy (`x & x = x`), the integers fold into one constant, a folded `0` absorbs the whole call, and a folded `-1` is dropped. A call with nothing to simplify returns `NULL` and stays unevaluated.

**Data structures.** The accumulator holds an `int64_t` and an optional owned `EXPR_BIGINT` node. `aacc_reserve` presizes that node to the widest bignum operand plus one limb, so the in-place ANDs never reallocate. Packed and `NDArray` operands are int64 buffers. The two-argument call is answered by the binary kernel `ndk_BitAnd_ii` in `src/ndinteger.c` before the builtin runs. For three or more operands, `bitand_ndarray` folds them one buffer pass at a time through the same kernel (`ndarray_map_binary2` / `ndarray_map_binary`).

**Complexity / limits.** The work is linear in the total operand size, O(Σ limbs) for bignums and O(n) per buffer pass for arrays. `Compile[]` lowers the call to `OP_BAND_I` in `src/compile/compile_emit_int.c`. Every surface computes the same int64 `a & b`, so the results agree bit for bit. A non-integer number such as `2.5` is not an error and is left in the call silently. There is no complement rule, so `BitAnd[x, BitNot[x]]` is not reduced to `0`.

- `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. Takes any number
  of arguments; `BitAnd[]` is `-1` (the identity) and `BitAnd[n]` is `n`.
  Threads over lists (`BitAnd[Range[70, 130], 17]`, `BitAnd[{1, 2}, 3, {4, 5}]`),
  including nested and empty ones (`BitAnd[{}]` and `BitAnd[{}, {}]` are `{}`).
- Negative integers are taken in two's complement (`BitAnd[-2, -3]` is `-4`).
  Integers of any size are exact: bignums go through GMP's `mpz_and`, read in
  place and ANDed straight into a presized result (no operand or result
  copies), and a result that fits in a machine integer is returned as one
  (`BitAnd[2^70 + 5, 7]` is `5`).
- Automatic symbolic simplification (AND is idempotent, `-1` is its identity
  and `0` absorbs):
  1. identical arguments collapse to one (`BitAnd[x, y, y, x]` is
     `BitAnd[x, y]`, `BitAnd[2.5, 2.5]` is `2.5`);
  2. the integers combine into one constant (`BitAnd[3, 5, x]` is
     `BitAnd[1, x]`). A constant of `0` absorbs everything, symbols and
     non-integers included (`BitAnd[1, 2, x]` and `BitAnd[0, 2.5]` are `0`); a
     constant of `-1` is dropped (`BitAnd[-1, x]` is `x`); any other constant
     stays inline (`BitAnd[-5, x]`).

  There are no complement or absorption rules: `BitAnd[x, BitNot[x]]` and
  `BitAnd[x, BitOr[x, y]]` stay as they are.
- **Packed / NDArray**: an exact int64 kernel (`ndk_BitAnd_ii`, plus
  vectorisable whole-buffer arms for array & scalar and array & array) in
  `src/ndinteger.c`, on the `AWARE` and `INT64_OK` lists. The n-ary form
  (`BitAnd[v, w, 7]`, `BitAnd[v, 7, 14]`) stays on the buffer, one pass per
  operand; a combined constant of `-1` costs no pass. A visible `NDArray` gives
  a visible `NDArray`. Operands that no int64 buffer can hold (a bignum, a
  symbol) take the exact List path. At 10^5 elements `BitAnd[v, 255]` and
  `BitAnd[v, w]` take about 0.04 and 0.05 ms, level with NumPy's `bitwise_and`.
- **Compile[]**: `OP_BAND_I` (total, never bails), folded left for any arity.
  It lowers at scalar shape, array & scalar, array & array and the n-ary array
  form, and `CompileDiagnostics` reports `Compiled -> True` for each. Scalar,
  List, packed, `NDArray` and compiled results agree bit for bit, `INT64_MIN`
  included.

**Attributes:** `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [Listable](../../expression-information/Listable/), [OneIdentity](../../expression-information/OneIdentity/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/), [Check](../../control-flow/Check/)

- Source: [`src/bitwise/bitand.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitand.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_jit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jit.c)
- Tests: [`tests/test_numeric_tower_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_stress.c)
- Tests: [`tests/test_packed_list.c`](https://github.com/stblake/mathilda/blob/main/tests/test_packed_list.c)

## Notes & additional examples

### Notes

- Attributes: `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. `BitAnd[]` is `-1`, the identity for AND.
- Integers have unlimited two's-complement width, so a negative operand has every
  high bit set.
- The symbolic rules are idempotence (`BitAnd[x, x]` is `x`), the identity `-1` and the
  absorbing `0`. A non-integer number is left in the call silently, with no message.
- The scalar, packed, `NDArray` and `Compile[]` paths compute the same int64 `a & b`.
- See also: `BitOr`, `BitXor`, `BitNot`, `BitGet`.
