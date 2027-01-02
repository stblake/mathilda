# IntegerDigits

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IntegerDigits[n]`**

gives the list of the decimal digits of the integer n (sign ignored).

**`IntegerDigits[n, b]`**

gives the base b digits, b an integer \> 1 (IntegerDigits::ibase otherwise).

**`IntegerDigits[n, b, len]`**

pads on the left with zeros to length len, or keeps the len least-significant digits; len must be a non-negative machine integer (IntegerDigits::intnm). Subquadratic for big n (GMP radix conversion for b \<= 62). Listable; a packed list is read straight off its buffer.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= IntegerDigits[58127]
Out[1]= {5, 8, 1, 2, 7}

In[2]:= IntegerDigits[58127, 16]
Out[2]= {14, 3, 0, 15}

In[3]:= IntegerDigits[Range[0, 7], 2, 3]
Out[3]= {{0, 0, 0}, {0, 0, 1}, {0, 1, 0}, {0, 1, 1}, {1, 0, 0}, {1, 0, 1}, {1, 1, 0}, {1, 1, 1}}

In[4]:= IntegerDigits[6345354, 10, 4]
Out[4]= {5, 3, 5, 4}
```

### Applications (6)

```mathematica
In[5]:= IntegerDigits[12345]
Out[5]= {1, 2, 3, 4, 5}

In[6]:= IntegerDigits[255, 16]
Out[6]= {15, 15}

In[7]:= IntegerDigits[255, 2]
Out[7]= {1, 1, 1, 1, 1, 1, 1, 1}

In[8]:= IntegerDigits[5, 2, 8]
Out[8]= {0, 0, 0, 0, 0, 1, 0, 1}

In[9]:= Total[IntegerDigits[2^100]]
Out[9]= 115

In[10]:= IntegerDigits[100!, 10][[1 ;; 5]]
Out[10]= {9, 3, 3, 2, 6}
```

## Options & behaviour

> **Packed arrays.** The one-argument form reads an `int64` buffer directly
> rather than materialising it. The result is ragged — a list per element, of
> differing lengths — so it is an ordinary list either way. The digit nodes and
> list heads are shared (reference-counted), so `IntegerDigits[Range[10^6]]`
> takes 0.36 s (the reference: 0.47 s; before: 1.23 s).

**Size limits (review 2, C7).** The padded length is checked before any path sizes a
buffer from it: `IntegerDigits[5, 2, 2^63 - 1]` (a segfault) and
`IntegerDigits[5, 2, 10^10]` abort with `General::nomem`; so does
`IntegerString[n, b, len]` with an infeasible `len`.

## Implementation notes

`builtin_integerdigits` returns the base-`b` digit list of `|n|` (default base 10, optional fixed length). It coerces `n` and `base` to GMP, then peels least-significant digits with a `mpz_tdiv_qr` divmod loop into a geometrically-grown `mpz_t` buffer (`O(log_b |n|)`), and emits them most-significant-first into a `List`. A length argument left-pads with zeros (or keeps only the low-order digits if shorter). Validates arity (`IntegerDigits::argb`), non-integer numeric `n` (`::int`), base `>= 2` (`::ibase`), and a non-negative machine-sized length (`::intnn`); symbolic `n` flows through as `NULL`.

- `Protected`, `Listable`. Threading distributes element-wise over a list
  of integers in any argument position, e.g. `IntegerDigits[{6, 7, 2}, 2]`
  and `IntegerDigits[7, {2, 3, 4}]`.
- `IntegerDigits[0]` returns `{0}` (single zero digit). With an explicit
  length, `IntegerDigits[0, b, len]` returns a list of `len` zeros.
- Bases > 10 are allowed; digit values range over `{0, ..., b-1}`.
- Machine integers take a word-sized loop. Bignums in bases up to 62 go
  through GMP's subquadratic `mpz_get_str`, and the digits are written
  straight into a packed `int64` list, which is how the reference returns them:
  `IntegerDigits[3^200000]` takes 0.0035 s (the reference: 0.0038 s; the
  old repeated division took 0.78 s). Larger bases fall back to repeated
  division.
- Messages, as in the reference: `IntegerDigits::ibase` (a base that is not an
  integer greater than 1) and `IntegerDigits::intnm` (a negative length).

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/)

- Source: [`src/int.c`](https://github.com/stblake/mathilda/blob/main/src/int.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_lists_and_iteration.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_lists_and_iteration.c)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_digit_count.c`](https://github.com/stblake/mathilda/blob/main/tests/test_digit_count.c)

## Notes & additional examples

### Notes

`IntegerDigits[n]` returns the decimal digits of `n` most-significant first;
`IntegerDigits[n, b]` works in base `b`, and a third argument left-pads (or
truncates to the least-significant) to a fixed length. Because Mathilda carries
arbitrary-precision integers, the digit list of a giant number such as `2^100`
or `100!` is exact — handy for digit-sum problems and divisibility tricks. The
sign of `n` is ignored.
