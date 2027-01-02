# BitOr

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitOr[n1, n2, ...]`**

gives the bitwise OR of the integers ni: the integer whose binary representation has ones at positions where any of the ni have ones.

<details>
<summary>Notes</summary>

Negative integers are taken in two's complement; integers of any size are exact. BitOr\[\] is 0. BitOr threads over lists. Identical arguments collapse (BitOr\[x, x\] is x), integers combine (BitOr\[1, 2, x\] is BitOr\[3, x\]), a -1 absorbs everything (BitOr\[-1, 2, x\] is -1) and a 0 is dropped (BitOr\[0, x\] is x).

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= BitOr[61, 15]
Out[1]= 63

In[2]:= BitOr[3^100, 5^100]
Out[2]= 7888609052210118054117297117069515706082347426840895402878464599718897

In[3]:= BitOr[3333, 5555, 7777, 9999]
Out[3]= 16383

In[4]:= {BitOr[x, y, y, x], BitOr[1, 2, x], BitOr[-1, 2, x], BitOr[0, x]}
Out[4]= {BitOr[x, y], BitOr[3, x], -1, x}

In[5]:= Outer[BitOr, {1, 0}, {1, 0}]
Out[5]= {{1, 1}, {1, 0}}
```

### Applications (6)

1100 OR 1010 = 1110

```mathematica
In[6]:= BitOr[12, 10]
Out[6]= 14
```

Two's complement: ...11000 OR 011 = ...11011

```mathematica
In[7]:= BitOr[-8, 3]
Out[7]= -5
```

Bignum operand

```mathematica
In[8]:= BitOr[2^80, 1]
Out[8]= 1208925819614629174706177
```

Sets the low bit of every element of a packed list

```mathematica
In[9]:= BitOr[Range[8], 1]
Out[9]= {1, 3, 3, 5, 5, 7, 7, 9}
```

Integers fold into one constant, and -1 absorbs everything

```mathematica
In[10]:= {BitOr[1, 2, x], BitOr[-1, x, 2.5]}
Out[10]= {BitOr[3, x], -1}
```

Lowers in Compile[]

```mathematica
In[11]:= CompileDiagnostics[{{n, _Integer}}, BitOr[n, 6]]
Out[11]= {"Compiled" -> True, "ResultType" -> "Integer", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 3}
```

## Options & behaviour

**Diagnostics**. None. A non-integer number (a Real, Rational or Complex) is
left in the call silently, exactly as a symbol is (`BitOr[2.5, 3]` stays
unevaluated and `Check` takes the value branch).

## Algorithm

bitor.c

BitOr[n1, n2, ...] -- the bitwise OR of the integers ni: the integer whose binary representation has a one wherever any of the ni does. Negative integers are read in two's complement (GMP's mpz_ior has exactly that semantics, so bignums of either sign are exact).

Attributes Flat, Listable, OneIdentity, Orderless, Protected. By the time the builtin runs the evaluator has flattened nested BitOr, threaded over plain Lists and sorted the arguments canonically, so identical arguments are adjacent.

Symbolic reduction (OR is idempotent, with identity 0 and absorbing -1) -- the exact dual of BitAnd:

```text
  1. identical arguments collapse to one (x | x = x), numeric or not:
       BitOr[x, y, y, x] -> BitOr[x, y],   BitOr[2.5, 2.5] -> 2.5
  2. the integers fold into one constant c (BitOr[1, 2, x] -> BitOr[3, x]);
     c == -1 (all bits on) absorbs everything, symbols and non-integers
     included (BitOr[-1, 2, x] -> -1, BitOr[-1, 2.5] -> -1), and c == 0 is
     dropped (BitOr[0, x] -> x). Any other constant stays inline.
  3. OneIdentity rebuild: nothing left -> 0, one argument -> itself,
     otherwise BitOr[...].
```

A non-integer number (2.5, 1/2, I) is NOT an error: it is left in the call exactly as a symbol is, silently (BitOr[2.5, 3] stays unevaluated with no message). There are no absorption/complement rules: BitOr[x, BitAnd[x, y]] and BitOr[x, BitNot[x]] are left alone.

Surfaces:

```text
  - packed / NDArray: the int64 binary kernel ndk_BitOr_ii (+ whole-buffer
    twins) in src/ndinteger.c handles the two-argument call before this
    builtin runs. The n-ary call (an array with several operands) is folded
    here, one buffer pass per operand, through the same kernel.
  - Compile[]: OP_BOR_I, folded left in src/compile/compile_emit_int.c.
```

All three compute the same int64 `a | b` as the machine-integer path below, so every surface agrees bit for bit.

## Implementation notes

**Algorithm.** `builtin_bitor` is the dual of `BitAnd`. The evaluator first flattens nested calls, threads over plain lists and sorts the arguments (`Flat`, `Listable`, `Orderless`). `BitOr[]` returns the identity `0` and a single argument is returned as is (`OneIdentity`). An all-integer call ORs machine operands into an `int64_t` that starts at `0`, and bignum operands into one private GMP result with `mpz_ior`. The two parts are merged at the end and the answer is demoted to a machine integer when it fits. `mpz_ior` uses two's-complement semantics, so negative bignums are exact. A mixed or symbolic call collapses runs of identical non-integers (`x | x = x`) and folds the integers into one constant. A folded `-1` (every bit on) absorbs everything, symbols and non-integers included, and a folded `0` is dropped.

**Data structures.** An int64 plus an optional owned `EXPR_BIGINT` accumulator, presized to the widest operand. Packed and `NDArray` operands are int64 buffers. The two-argument call is answered by `ndk_BitOr_ii` (and its whole-buffer twins) in `src/ndinteger.c`. A call with more operands is folded one buffer pass per operand through that kernel.

**Complexity / limits.** The work is linear in operand size. `Compile[]` lowers the call to `OP_BOR_I`, folded left. Every surface computes the same int64 `a | b`. A non-integer number is left in the call silently. There are no absorption or complement rules: `BitOr[x, BitAnd[x, y]]` and `BitOr[x, BitNot[x]]` are left alone.

- `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. Takes any number
  of arguments; `BitOr[]` is `0` (the identity) and `BitOr[n]` is `n`. Threads
  over lists (`BitOr[Range[-40, 40], 17]`, `BitOr[{1, 2}, 8, {4, 5}]`),
  including nested and empty ones (`BitOr[{}]` and `BitOr[{}, {}]` are `{}`).
- Negative integers are taken in two's complement (`BitOr[-2, -3]` is `-1`).
  Integers of any size are exact: bignums go through GMP's `mpz_ior`, read in
  place and ORed straight into a presized result (no operand or result
  copies). A result that fits in a machine integer is returned as one, which
  happens whenever a negative operand sign-extends over a larger positive one
  (`BitOr[-5, 2^70]` is `-5`).
- Automatic symbolic simplification, the dual of BitAnd (OR is idempotent, `0`
  is its identity and `-1`, all bits on, absorbs):
  1. identical arguments collapse to one (`BitOr[x, y, y, x]` is
     `BitOr[x, y]`, `BitOr[2.5, 2.5]` is `2.5`);
  2. the integers combine into one constant (`BitOr[1, 2, x]` is
     `BitOr[3, x]`). A constant of `-1` absorbs everything, symbols and
     non-integers included (`BitOr[-1, 2, x]` and `BitOr[-1, 2.5]` are `-1`); a
     constant of `0` is dropped (`BitOr[0, x]` is `x`); any other constant
     stays inline (`BitOr[-5, x]`).

  There are no complement or absorption rules: `BitOr[x, BitNot[x]]` and
  `BitOr[x, BitAnd[x, y]]` stay as they are.
- **Packed / NDArray**: an exact int64 kernel (`ndk_BitOr_ii`, plus
  vectorisable whole-buffer arms for array | scalar and array | array) in
  `src/ndinteger.c`, on the `AWARE` and `INT64_OK` lists. The n-ary form
  (`BitOr[v, w, 7]`, `BitOr[v, 8, 16]`) stays on the buffer, one pass per
  operand; a combined constant of `0` costs no pass. A visible `NDArray` gives
  a visible `NDArray`. Operands that no int64 buffer can hold (a bignum, a
  symbol) take the exact List path. At 10^5 elements `BitOr[v, 255]`,
  `BitOr[v, w]` and `BitOr[u, v, w]` take about 0.035, 0.044 and 0.089 ms,
  level with NumPy's `bitwise_or` (0.034, 0.043, 0.085 ms).
- **Compile[]**: `OP_BOR_I` (total, never bails), folded left for any arity.
  It lowers at scalar shape, array | scalar, array | array and the n-ary array
  form, and `CompileDiagnostics` reports `Compiled -> True` for each, so
  auto-compilation picks it up. Scalar, List, packed, `NDArray` and compiled
  results agree bit for bit, `INT64_MIN` included.

**Attributes:** `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [Listable](../../expression-information/Listable/), [OneIdentity](../../expression-information/OneIdentity/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/), [Check](../../control-flow/Check/)

- Source: [`src/bitwise/bitor.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitor.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_jit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jit.c)
- Tests: [`tests/test_numeric_tower_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_stress.c)

## Notes & additional examples

### Notes

- Attributes: `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`. `BitOr[]` is `0`.
- Negative integers are read in two's complement with unlimited width.
- The symbolic rules are idempotence, the identity `0` and the absorbing `-1`. A
  non-integer number is left in the call with no message.
- The scalar, packed, `NDArray` and `Compile[]` paths agree bit for bit.
- See also: `BitAnd`, `BitXor`, `BitSet`.
