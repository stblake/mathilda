# BitShiftRight

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BitShiftRight[n, k]`**

shifts the binary bits in the integer n to the right by k places, dropping bits shifted past the units position.

**`BitShiftRight[n]`**

**`BitShiftRight[n, k]`**

is IntegerPart\[n / 2^k\], for integers of any size, so a negative n rounds toward zero (BitShiftRight\[-5, 1\] is -2). A negative k shifts to the left. A non-integer number n is scaled by 2^-k (each part of a complex n separately). k must be a machine-sized integer. BitShiftRight threads over lists.

<details>
<summary>Notes</summary>

shifts one bit to the right.

</details>

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (7)

```mathematica
In[1]:= BitShiftLeft[32, 3]
Out[1]= 256

In[2]:= BitShiftLeft[2^200 - 1, 7]
Out[2]= 205688069665150755269371147819668813122841983204197482918576000

In[3]:= BitShiftLeft[{1, 2, 4, 16}, 2]
Out[3]= {4, 8, 16, 64}

In[4]:= BitShiftRight[32, 7]
Out[4]= 0

In[5]:= BitShiftRight[2^200 - 1, 7]
Out[5]= 12554203470773361527671578846415332832204710888928069025791

In[6]:= BitShiftRight[{1, 2, 4, 16}, 2]
Out[6]= {0, 0, 1, 4}

In[7]:= {BitShiftRight[-5, 1], BitShiftLeft[5, -1], BitShiftRight[3 + 5 I, 1]}
Out[7]= {-2, 2, 1 + 2*I}
```

### Applications (7)

Drops the three low bits

```mathematica
In[8]:= BitShiftRight[40, 3]
Out[8]= 5
```

Negative integers truncate toward zero

```mathematica
In[9]:= BitShiftRight[{-8, -7, -1}, 1]
Out[9]= {-4, -3, 0}
```

A bignum shifts down to a machine integer

```mathematica
In[10]:= BitShiftRight[2^100, 90]
Out[10]= 1024
```

One argument shifts by one place; a negative count shifts left

```mathematica
In[11]:= {BitShiftRight[7], BitShiftRight[5, -2]}
Out[11]= {3, 20}
```

Each part of a Gaussian integer shifts

```mathematica
In[12]:= BitShiftRight[3 + 5 I, 1]
Out[12]= 1 + 2*I
```

A packed list stays packed

```mathematica
In[13]:= Developer`PackedArrayQ[BitShiftRight[Range[10, 50, 10], 2]]
Out[13]= True
```

Lowers in Compile[]

```mathematica
In[14]:= CompileDiagnostics[{{n, _Integer}}, BitShiftRight[n, 3]]
Out[14]= {"Compiled" -> True, "ResultType" -> "Integer", "Instructions" -> 3, "CommonSubexpressions" -> 0, "InstructionsUnoptimized" -> 3}
```

## Algorithm

bitshiftright.c

BitShiftRight[n, k] -- the bits of the integer n shifted k places to the right, dropping the bits shifted past the units position: IntegerPart[n / 2^k], which truncates toward zero (BitShiftRight[-5, 1] is -2, not the arithmetic shift's -3). BitShiftRight[n] shifts by one place, and a negative k shifts left. Works on integers of any size.

BitShiftRight[n, k] is BitShiftLeft[n, -k] on every argument, so the whole implementation -- the domain, messages and surfaces -- is bitshift_eval in bitshiftleft.c, called here with the opposite direction. The machine surfaces call ndint_bitshiftright_i64 (src/ndinteger.h), which is ndint_bitshiftleft_i64 with k negated.

Attributes Listable, Protected.

## Implementation notes

**Algorithm.** `builtin_bitshiftright` is one call, `bitshift_eval(res, "BitShiftRight", -1)`. It is `BitShiftLeft[n, -k]` on every argument, and shares its domain, messages and surfaces through the core in `src/bitwise/bitshiftleft.c`. For an integer `n`, the result is `IntegerPart[n / 2^k]`, which truncates toward zero. So `BitShiftRight[-5, 1]` is `-2`, not the `-3` an arithmetic shift would give. `BitShiftRight[n]` shifts by one place and a negative `k` shifts left. The machine path is `ndint_bitshiftright_i64`, which is `ndint_bitshiftleft_i64` with `k` negated. Bignums use GMP. Non-integer numbers are multiplied by `2^-k`. A `Complex` shifts each part, so integer parts still truncate (`BitShiftRight[3 + 5 I, 1]` is `1 + 2 I`).

**Data structures.** Scalars and int64 buffers. Packed and `NDArray` operands use the `ndk_BitShiftRight_*` kernels in `src/ndinteger.c`.

**Complexity / limits.** O(1) on machine integers and O(limbs) on bignums. A non-integer numeric count raises `::intm`, and a non-integer shifted right past the exponent range raises `General::unfl` and returns `Underflow[]`. `Compile[]` lowers the call to `OP_BSHR_I`. Every surface agrees bit for bit.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [IntegerPart](../../arithmetic/IntegerPart/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/)

- Source: [`src/bitwise/bitshiftright.c`](https://github.com/stblake/mathilda/blob/main/src/bitwise/bitshiftright.c)
- Specification: [`docs/spec/builtins/bitwise.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/bitwise.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_jit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jit.c)
- Tests: [`tests/test_numeric_tower_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_stress.c)

## Notes & additional examples

### Notes

- `BitShiftRight[n, k]` equals `BitShiftLeft[n, -k]` for every argument.
- For a negative integer the result truncates toward zero (`-7` shifted by one is `-3`),
  so it is not the two's-complement arithmetic shift, which floors.
- Attributes: `Listable`, `Protected`.
- The scalar, packed, `NDArray` and `Compile[]` paths agree bit for bit.
- See also: `BitShiftLeft`, `Quotient`, `IntegerPart`.
