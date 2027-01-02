# FromDigits

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FromDigits[list]`**

constructs a number from a list of decimal digits, most significant first.

**`FromDigits[list, b]`**

takes the digits in base b -- any base: integer, rational, symbolic, even 0 or -10.

**`FromDigits[{list, e}, b]`**

places the point so the value is sum d\_i b^(e - i); a trailing sublist of list repeats forever (FromDigits\[{{1, 2, {3, 4}}, 2}\] is 1222/99), inverting RealDigits.

**`FromDigits["string", b]`**

reads digits 0-9 and letters a-z (A-Z) as 10-35.

**`FromDigits["string", "Roman"]`**

reads a Roman numeral (FromRomanNumeral::nrom and $Failed if it is not one). Symbolic digits in a numeric base give the Horner form 10 (10 a + b) + c; a symbolic base the expanded sum. Subquadratic for long digit lists.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= FromDigits[{5, 1, 2, 8}]
Out[1]= 5128

In[2]:= FromDigits[{1, 0, 1, 1, 0, 1, 1}, 2]
Out[2]= 91

In[3]:= FromDigits["1A3C"]
Out[3]= 2042

In[4]:= FromDigits[IntegerDigits[2^100]]
Out[4]= 1267650600228229401496703205376

In[5]:= FromDigits[{a, b, c, d, e}, x]
Out[5]= e + d x + c x^2 + b x^3 + a x^4
```

### Applications (5)

```mathematica
In[6]:= FromDigits[{1, 2, 3, 4}]
Out[6]= 1234

In[7]:= FromDigits[{1, 0, 1, 1}, 2]
Out[7]= 11

In[8]:= FromDigits["deadbeef", 16]
Out[8]= 3735928559

In[9]:= FromDigits[IntegerDigits[2^100], 10]
Out[9]= 1267650600228229401496703205376

In[10]:= FromDigits[{d2, d1, d0}, b]
Out[10]= d0 + b d1 + b^2 d2
```

## Implementation notes

`builtin_fromdigits` is the inverse of `IntegerDigits`/`IntegerString` (default base 10). For a `List` of digits it Horner-folds `value = value*base + digit` in GMP; symbolic digits or a symbolic base produce a polynomial in the base via the evaluator instead. For a `String` argument each character is mapped to a digit value in `[0, 36)` and folded with an integer base (`FromDigits["abc", b]`); a symbolic/non-integer base over a string is left unevaluated. Validates arity (`FromDigits::argb`) and integer base `>= 2` (`::ibase`).

- `Protected` (intentionally not `Listable`: the first argument *is* a list).
- Inverse of `IntegerDigits` / `IntegerString`. Since `IntegerDigits` discards
  the sign of `n`, `FromDigits[IntegerDigits[n]]` is `Abs[n]`, not `n`.
- Digits in the list (and characters in the string) need *not* be smaller
  than the base; they are carried via Horner's evaluation, matching
  the reference (e.g. `FromDigits[{7, 11, 0, 0, 0, 122}] == 810122`,
  `FromDigits["1A3C"] == 2042`).
- Any integer base is accepted for a list, as in the reference:
  `FromDigits[{1, 2, 3}, 1]` is `6`, `FromDigits[{1, 2, 3}, -10]` is `83`.
- The all-integer case is exact in GMP. Digit lists in bases up to 62 and
  strings in bases up to 36 go through `mpz_set_str` (subquadratic). A packed
  `int64` digit list is read in place (FromDigits is on `AWARE`): 10^5 digits
  take 0.0018 s, against 0.27 s before and 0.0015 s in the reference.
- With a numeric base and symbolic digits the result is the Horner form
  (`FromDigits[{a, b, c}]` is `c + 10 (b + 10 a)`, as in the reference); a
  symbolic base gives the expanded sum `d[n-1] + d[n-2] x + ...`. For a string,
  the base must be an integer; a symbolic base over a string stays unevaluated
  (silently).
- `FromDigits[]` emits `FromDigits::argt`.
- Edge cases: `FromDigits[{}] == 0`, `FromDigits[""] == 0`,
  `FromDigits[{0, 0, 1, 2, 3}] == 123` (leading zeros are inert).

**Attributes:** `Protected`.

## References

**See also:** [RealDigits](../../arithmetic/RealDigits/), [$Failed](../../control-flow/$Failed/), [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [IntegerDigits](../../arithmetic/IntegerDigits/), [IntegerString](../../arithmetic/IntegerString/)

- Source: [`src/int.c`](https://github.com/stblake/mathilda/blob/main/src/int.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_experimental_ec.c`](https://github.com/stblake/mathilda/blob/main/tests/test_experimental_ec.c)
- Tests: [`tests/test_factor_digits_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factor_digits_review.c)
- Tests: [`tests/test_from_digits.c`](https://github.com/stblake/mathilda/blob/main/tests/test_from_digits.c)

## Notes & additional examples

### Notes

`FromDigits` evaluates a digit list most-significant-first via Horner's method.
A second argument fixes the base: `{1, 0, 1, 1}` in base 2 is `11`, and the hex
string `"deadbeef"` (letters `a`-`z` denoting 10-35) is `3735928559`. Because the
arithmetic is exact arbitrary-precision, round-tripping a 31-digit number through
`IntegerDigits`/`FromDigits` reproduces it exactly. With symbolic digits or base,
the Horner recurrence is returned as a polynomial, `d0 + b d1 + b^2 d2` — the
inverse construction to `IntegerDigits`.
