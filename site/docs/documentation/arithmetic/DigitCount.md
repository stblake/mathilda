# DigitCount

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DigitCount[n]`**

gives the counts of digits 1, 2, ..., 9, 0 in the decimal digits of n.

**`DigitCount[n, b]`**

gives the counts of 1, 2, ..., b-1, 0 in base b.

**`DigitCount[n, b, d]`**

gives the number of digits d; a list of d gives a list of counts. The sign of n is ignored. 0 is the single digit 0 (but has no digits in base 2). A real n counts the digits of RealDigits\[n, b\]. A bad base draws DigitCount::base, a bad digit ::digp, a rational n ::int.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= DigitCount[2147, 2, 1]
Out[1]= 5

In[2]:= DigitCount[2147, 2]
Out[2]= {5, 7}

In[3]:= DigitCount[100!]
Out[3]= {15, 19, 10, 10, 14, 19, 7, 14, 20, 30}
```

### Applications (4)

```mathematica
In[4]:= DigitCount[1234567890]
Out[4]= {1, 1, 1, 1, 1, 1, 1, 1, 1, 1}

In[5]:= DigitCount[100!]
Out[5]= {15, 19, 10, 10, 14, 19, 7, 14, 20, 30}

In[6]:= DigitCount[255, 2]
Out[6]= {8, 0}

In[7]:= DigitCount[2^1000, 10, 0]
Out[7]= 28
```

## Implementation notes

`builtin_digitcount` tallies base-`b` digit occurrences of `|n|` (default base 10). The 3-argument form `DigitCount[n, b, d]` returns the scalar count of digit `d` (`dc_count_one_digit`); the 1/2-argument form returns the histogram `{c(1), c(2), ..., c(b-1), c(0)}` — digit 0 last — built by `dc_build_histogram` into a `calloc`'d `int64` array. Validates arity (`DigitCount::argb`), numeric non-integer `n` (`::int`), base `>= 2` (`::base`, also for fractional bases), digit in `[0, base)` (`::digit`), and caps the list-form base to avoid OOM (`::ovfl`); symbolic `n` returns `NULL`.

- `Protected`, not `Listable` (as in the reference), but a list in the **first**
  argument threads explicitly: `DigitCount[{1, 0, 1}, 2]` is
  `{{1, 0}, {0, 0}, {1, 0}}`. A non-numeric element emits `DigitCount::int`
  for the whole call, and a list as the base emits `DigitCount::base`.
- `DigitCount[n, b, {d1, d2, ...}]` is the list of the individual counts.
- `0` counts as the single digit 0 (`DigitCount[0]` is
  `{0, 0, 0, 0, 0, 0, 0, 0, 0, 1}`), except in base 2, where it is `{0, 0}`.
  Both match the reference.
- A real `n` counts the digits `RealDigits[n, b]` gives:
  `DigitCount[2.5, 2]` is `{2, 51}`.
- A digit that is not an integer in `[0, b)` emits `DigitCount::digp`.
- Defining property: `Total[DigitCount[n, b]] == IntegerLength[n, b]` for
  any `n != 0`, and `DigitCount[n, b, d] == Count[IntegerDigits[n, b], d]`.
- The 3-argument form supports arbitrary-precision base `b` and digit `d`
  (bignum); the 1/2-argument form caps `b` at `2^20` for the list-returning
  path -- beyond that, `DigitCount::ovfl` fires and the call is left
  unevaluated. Use the 3-argument form for very large bases.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/)

- Source: [`src/int.c`](https://github.com/stblake/mathilda/blob/main/src/int.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_digit_count.c`](https://github.com/stblake/mathilda/blob/main/tests/test_digit_count.c)
- Tests: [`tests/test_factor_digits_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factor_digits_review.c)
- Tests: [`tests/test_linkedlist_numeric.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_numeric.c)

## Notes & additional examples

### Notes

`DigitCount[n]` tallies how often each digit appears in the base-10 expansion of
`n`, in the order `1, 2, ..., 9, 0` (note that `0` is reported last). The pandigital
number `1234567890` therefore gives ten ones. The distribution of the 158 digits of
`100!` shows the histogram for a large factorial. With a base argument,
`DigitCount[n, b]` works in any radix — `DigitCount[255, 2] = {8, 0}` recovers the
binary population count (255 is `11111111`). The three-argument form
`DigitCount[n, b, d]` returns just the count of digit `d`; here `2^1000` (a 302-digit
number) contains 28 zeros. The sign of `n` is ignored and `DigitCount[0]` is all
zeros.
