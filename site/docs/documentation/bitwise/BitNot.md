# BitNot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitNot[n]`**

gives the bitwise NOT of the integer n: ones become zeros and vice versa.

**`BitNot[BitNot[x]]`**

is x; non-integer arguments are left unevaluated.

<details>
<summary>Notes</summary>

Integers are taken in two's complement with an unlimited number of digits, so BitNot\[n\] is -1 - n (BitNot\[0\] is -1); integers of any size are exact. BitNot threads over lists.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= BitNot[7]
Out[1]= -8

In[2]:= BitNot[Range[-10, 10]]
Out[2]= {9, 8, 7, 6, 5, 4, 3, 2, 1, 0, -1, -2, -3, -4, -5, -6, -7, -8, -9, -10, -11}

In[3]:= BitNot[2^70]
Out[3]= -1180591620717411303425

In[4]:= {BitNot[BitNot[x]], BitXor[-1, BitNot[x]]}
Out[4]= {x, x}

In[5]:= BitNot[] BitNot::argx: BitNot called with 0 arguments; 1 argument is expected.
```

### Applications (6)

All bits on is -1 in two's complement

```mathematica
In[6]:= BitNot[0]
Out[6]= -1
```

Always -1 - n, for bignums too

```mathematica
In[7]:= BitNot[{5, -5, 2^70}]
Out[7]= {-6, 4, -1180591620717411303425}
```

The int64 complement is total

```mathematica
In[8]:= BitNot[-2^63]
Out[8]= 9223372036854775807
```

The involution rule

```mathematica
In[9]:= BitNot[BitNot[x]]
Out[9]= x
```

A non-integer stays unevaluated

```mathematica
In[10]:= BitNot[2.5]
Out[10]= BitNot[2.5]
```

Lowers in Compile[] at array shape

```mathematica
In[11]:= CompileDiagnostics[{{v, _Integer, 1}}, BitNot[v]]
Out[11]= {"Compiled" -> True, "ResultType" -> "Array", "Instructions" -> 2, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 2}
```

## Options & behaviour

**Diagnostics**. `BitNot::argx` for a call that does not have exactly one
argument (`BitNot[]`, `BitNot[1, 2]`). It goes through the message funnel, so
`Quiet` silences it and `Check` sees it. A non-integer number (a Real,
Rational or Complex) is left in the call silently, exactly as a symbol is
(`BitNot[2.5]` stays unevaluated and `Check` takes the value branch).

## Algorithm

bitnot.c

BitNot[n] -- the bitwise NOT of the integer n: ones become zeros and vice versa. Integers are taken in two's complement with an unlimited number of digits, so BitNot[n] is exactly -1 - n (BitNot[0] is -1, all bits on). GMP's mpz_com has precisely that semantics, so bignums of either sign are exact; the int64 complement ~n is total (BitNot[-2^63] is 2^63 - 1).

Attributes Listable, Protected. The evaluator threads plain Lists before the builtin runs, so it only ever sees one element.

Symbolic reduction: BitNot is an involution, so BitNot[BitNot[x]] -> x. Nothing else: BitNot[-1 - x] stays as it is. A non-integer number (2.5, 1/2, I, Pi) is NOT an error: it is left unevaluated silently, like a symbol. The wrong argument count emits BitNot::argx.

Surfaces:

```text
  - packed / NDArray: the int64 unary kernel ndk_BitNot_ii and its
    whole-buffer twin ndk_BitNot_whole in src/ndinteger.c answer before this
    builtin runs.
  - Compile[]: OP_BNOT_I in src/compile/compile_emit_int.c.
```

All three compute the same int64 `~n` as the machine-integer path below, so every surface agrees bit for bit.

## Implementation notes

**Algorithm.** `builtin_bitnot` treats integers as two's complement with unlimited width, so `BitNot[n]` is exactly `-1 - n`. A machine integer returns `~n`, which is total on int64: `BitNot[-2^63]` is `2^63 - 1`. A bignum is complemented into a fresh node with GMP's `mpz_com` and demoted by `expr_bigint_normalize` when the result fits in int64. The only symbolic rule is the involution `BitNot[BitNot[x]] -> x`. Any other argument, including a non-integer number, is left unevaluated silently. A wrong argument count emits `BitNot::argx` through `mth_message`.

**Data structures.** Scalars only. The operand may be shared and is never written. `Listable` threading is done by the evaluator. Packed and `NDArray` int64 buffers are handled before the builtin runs by the unary kernel `ndk_BitNot_ii` and its whole-buffer twin `ndk_BitNot_whole` in `src/ndinteger.c`.

**Complexity / limits.** O(1) for a machine integer and O(limbs) for a bignum. `Compile[]` lowers the call to `OP_BNOT_I` in `src/compile/compile_emit_int.c` at scalar and array shapes. Every surface computes the same int64 `~n`. `BitNot[-1 - x]` is not rewritten.

- `Listable`, `Protected`. Integers are taken in two's complement with an
  unlimited number of digits, so `BitNot[n]` is exactly `-1 - n`: `BitNot[0]`
  is `-1` (all bits on) and `BitNot[7]` is `-8`. Threads over lists, including
  nested and empty ones (`BitNot[{}]` is `{}`).
- Exact at any size. Machine integers complement in int64, which is total
  (`BitNot[-2^63]` is `2^63 - 1`). Bignums go through GMP's `mpz_com` into a
  fresh node, never touching the operand; a result that fits in a machine
  integer is returned as one (`BitNot[2^63]` is `-2^63 - 1`, `BitNot[-2^63 - 1]`
  is `2^63`).
- Automatic symbolic simplification: BitNot is an involution, so
  `BitNot[BitNot[x]]` is `x`. This also completes BitXor's `-1` extraction:
  `BitXor[-1, BitNot[x]]` is `x`. There are no other rules: `BitNot[-1 - x]`
  and `BitAnd[x, BitNot[x]]` stay as they are.
- **Packed / NDArray**: an exact int64 unary kernel (`ndk_BitNot_ii`, with a
  vectorisable whole-buffer arm `ndk_BitNot_whole`) in `src/ndinteger.c`, on
  the `AWARE` and `INT64_OK` lists. A packed array stays packed; a visible
  `NDArray` gives a visible `NDArray`. A real buffer has no integer answer, so
  its elements stay unevaluated, as the scalar does. At 10^5 elements
  `BitNot[v]` takes about 0.038 ms, level with NumPy's `invert` (0.034 ms).
  At 10^7 elements it takes 22 ms against 18.5 ms; both are bound by memory
  bandwidth.
- **Compile[]**: `OP_BNOT_I` (total, never bails). It lowers at scalar and
  array shape, and `CompileDiagnostics` reports `Compiled -> True` for both.
  Auto-compilation picks it up: `Table[x + BitNot[Floor[x]], {x, 0., 99999.}]`
  takes 1.9 ms compiled and 84 ms interpreted, with the same answer. Scalar,
  List, packed, `NDArray` and compiled results agree bit for bit, `INT64_MIN`
  included.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/)

- Source: [`src/bitwise/bitnot.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitnot.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_numeric_tower_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_stress.c)

## Notes & additional examples

### Notes

- `BitNot[n]` equals `-1 - n` for every integer, machine or bignum.
- Attributes: `Listable`, `Protected`.
- A non-integer argument is left unevaluated with no message. A wrong argument count
  raises `BitNot::argx`.
- The scalar, packed, `NDArray` and `Compile[]` paths agree bit for bit.
- See also: `BitAnd`, `BitXor`, `BitLength`.
