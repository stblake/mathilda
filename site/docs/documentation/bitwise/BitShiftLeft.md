# BitShiftLeft

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitShiftLeft[n, k]`**

shifts the binary bits in the integer n to the left by k places, padding with zeros on the right.

**`BitShiftLeft[n]`**

**`BitShiftLeft[n, k]`**

is n 2^k, for integers of any size. A negative k shifts to the right, truncating toward zero. A non-integer number n is scaled by 2^k (each part of a complex n separately). k must be a machine-sized integer. BitShiftLeft threads over lists.

<details>
<summary>Notes</summary>

shifts one bit to the left.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

5 * 2^3

```mathematica
In[1]:= BitShiftLeft[5, 3]
Out[1]= 40
```

Grows into a bignum

```mathematica
In[2]:= BitShiftLeft[1, 100]
Out[2]= 1267650600228229401496703205376
```

Negative integers shift exactly; one argument shifts by one place

```mathematica
In[3]:= {BitShiftLeft[-3, 2], BitShiftLeft[5]}
Out[3]= {-12, 10}
```

A negative count shifts right, truncating toward zero

```mathematica
In[4]:= BitShiftLeft[-5, -1]
Out[4]= -2
```

Threads over a packed list

```mathematica
In[5]:= BitShiftLeft[Range[5], 2]
Out[5]= {4, 8, 12, 16, 20}
```

A non-integer is scaled by 2^k

```mathematica
In[6]:= BitShiftLeft[1.5, 3]
Out[6]= 12.0
```

Lowers in Compile[] at array shape

```mathematica
In[7]:= CompileDiagnostics[{{v, _Integer, 1}}, BitShiftLeft[v, 3]]
Out[7]= {"Compiled" -> True, "ResultType" -> "Array", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 3}
```

## Algorithm

bitshiftleft.c

BitShiftLeft[n, k] -- the bits of the integer n shifted k places to the left, padding with zeros on the right: n * 2^k. BitShiftLeft[n] shifts by one place. A negative k shifts RIGHT, and a right shift truncates toward zero: BitShiftLeft[n, -k] is IntegerPart[n / 2^k], so BitShiftLeft[-5, -1] is -2 (not the arithmetic shift's -3). Works on integers of any size.

This file also holds bitshift_eval, the core BitShiftRight (bitshiftright.c) shares: the two heads differ only in the sign of k.

Attributes Listable, Protected. The evaluator threads plain Lists before the builtin runs, so it only ever sees one (n, k) pair.

Domain:

```text
  - n an Integer: the exact shift (int64 or GMP).
  - n another exact or inexact number: n * 2^k. Machine reals scale exactly
    with ldexp and MPFR with mpfr_mul_2si, keeping the precision; Rational
    goes through Times. A Complex n shifts each part, so integer parts
    still truncate (BitShiftRight[3 + 5 I, 1] is 1 + 2 I) while a rational
    part halves exactly.
  - Indeterminate and every infinity are unchanged, as n * 2^k leaves them.
  - k not a machine-sized Integer but a number (1.5, 2., 2^70) gives
    ::intm and stays unevaluated; 0 or 3+ arguments give ::argt.
  - A symbolic n or k (x, Pi) stays unevaluated with no message.
  - A left shift too large for GMP to represent gives General::ovfl and
    Overflow[], instead of aborting the process; a non-integer shifted
    right that far gives General::unfl and Underflow[] (a machine real,
    a signed 0.). Zero is 0 for every count.
```

Surfaces:

```text
  - packed / NDArray: the int64 kernels ndk_BitShiftLeft_* and
    ndk_BitShiftRight_* in src/ndinteger.c answer before this builtin runs.
  - Compile[]: OP_BSHL_I / OP_BSHR_I in src/compile/compile_emit_int.c.
```

All of them, and the machine path below, call ndint_bitshiftleft_i64, so every surface agrees bit for bit; where it declines (a bignum answer) each surface falls back to this builtin's GMP path.

## Implementation notes

**Algorithm.** `builtin_bitshiftleft` calls `bitshift_eval(res, "BitShiftLeft", +1)`. `BitShiftRight` shares that core with the direction reversed. `BitShiftLeft[n]` shifts by one place. For an integer `n`, the result is `n * 2^k`. A negative `k` shifts right with truncation toward zero, so `BitShiftLeft[-5, -1]` is `-2` (`IntegerPart[n / 2^k]`). A machine integer goes through the shared helper `ndint_bitshiftleft_i64`. When the result needs a bignum, the helper declines and the shift is done with GMP. Other numbers are scaled by `2^k`. A machine real uses `ldexp`, MPFR uses `mpfr_mul_2si` with the precision kept, a `Rational` goes through `Times`, and a `Complex` shifts each part. `Indeterminate` and the infinities are unchanged.

**Data structures.** Scalars and int64 buffers. Packed and `NDArray` operands are handled before the builtin runs by the `ndk_BitShiftLeft_*` kernels in `src/ndinteger.c`, which call the same helper.

**Complexity / limits.** O(1) on machine integers and O(limbs) on bignums. A shift count that is a number but not a machine integer (`1.5`, `2^70`) raises `BitShiftLeft::intm` and leaves the call unevaluated. Zero or three or more arguments raise `::argt`. A symbolic argument is left silently. A left shift too large for GMP raises `General::ovfl` and returns `Overflow[]` instead of aborting. `Compile[]` lowers the call to `OP_BSHL_I`.

**Attributes:** `Listable`, `Protected`.

## References

- Source: [`src/bitwise/bitshiftleft.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitshiftleft.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_audit_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_bitwise.c)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_ndarray.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndarray.c)
- Tests: [`tests/test_numeric_tower_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_stress.c)

## Notes & additional examples

### Notes

- `BitShiftLeft[n, k]` is `n * 2^k`. With a negative `k` it is `IntegerPart[n / 2^-k]`,
  which truncates toward zero, not toward minus infinity.
- Attributes: `Listable`, `Protected`.
- A non-integer numeric shift count such as `1.5` raises `BitShiftLeft::intm` and stays
  unevaluated. A shift too large for GMP gives `Overflow[]`.
- The scalar, packed, `NDArray` and `Compile[]` paths share `ndint_bitshiftleft_i64`.
- See also: `BitShiftRight`, `BitLength`.
