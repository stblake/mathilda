# IntegerReverse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IntegerReverse[n]`**

gives the integer whose decimal digits are those of n reversed.

**`IntegerReverse[n, b]`**

reverses the base-b digits.

**`IntegerReverse[n, b, len]`**

reverses the last len base-b digits of n, zero-padded on the left, i.e. FromDigits\[Reverse\[IntegerDigits\[n, b, len\]\], b\]. The sign of n is kept. Listable.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= IntegerReverse[1234]
Out[1]= 4321
```

Trailing zeros disappear

```mathematica
In[2]:= IntegerReverse[1200]
Out[2]= 21
```

In base 2: 110 becomes 011

```mathematica
In[3]:= IntegerReverse[6, 2]
Out[3]= 3
```

Read as 00012, so the result is 21000

```mathematica
In[4]:= IntegerReverse[12, 10, 5]
Out[4]= 21000
```

Only the last three digits, 345

```mathematica
In[5]:= IntegerReverse[12345, 10, 3]
Out[5]= 543
```

The sign is kept

```mathematica
In[6]:= IntegerReverse[-123]
Out[6]= -321
```

Threads over lists

```mathematica
In[7]:= IntegerReverse[{12, 345}]
Out[7]= {21, 543}
```

```mathematica
In[8]:= IntegerReverse[2^100]
Out[8]= 6735023076941049228220060567621
```

Palindromes

```mathematica
In[9]:= Select[Range[100, 200], IntegerReverse[#] == # &]
Out[9]= {101, 111, 121, 131, 141, 151, 161, 171, 181, 191}
```

Primes that are still prime backwards

```mathematica
In[10]:= Select[Range[13, 200], PrimeQ[#] && PrimeQ[IntegerReverse[#]] && IntegerReverse[#] != # &]
Out[10]= {13, 17, 31, 37, 71, 73, 79, 97, 107, 113, 149, 157, 167, 179, 199}
```

The bit-reversal order of a fast Fourier transform

```mathematica
In[11]:= IntegerReverse[Range[0, 7], 2, 3]
Out[11]= {0, 4, 2, 6, 1, 5, 3, 7}
```

Reverse and add until a palindrome appears

```mathematica
In[12]:= NestWhileList[# + IntegerReverse[#] &, 87, IntegerReverse[#] != # &]
Out[12]= {87, 165, 726, 1353, 4884}
```

## Implementation notes

**Algorithm.** `builtin_integerreverse` takes digits off the low end of `|n|` and appends them to a running result: `r = r b + (m mod b)`, `m = floor(m/b)`. No list of digits is made. Without a length, a 64-bit `n` runs this loop in machine integers in `ndint_integer_reverse_i64` (`src/ndinteger.c`), which gives up if the reversed number overflows. All other cases use the same loop in GMP integers.

With a length `len` the loop stops after `len` digits, so higher digits are ignored. If `n` has fewer digits, the result is multiplied by `b` for each missing one, because the zeros that pad `n` on the left stand at the right after reversal. The sign is put back at the end.

**Data structures.** Two integers, the remaining part of `n` and the result. The 64-bit helper also serves packed arrays and `Compile[]`, for the forms with one and two arguments.

**Complexity / limits.** One division and one multiplication per digit. In the GMP path each costs time in proportion to the length of the number, so the total is quadratic in the number of digits. A base below 2, a negative length or a non-integer argument leaves the call unevaluated; a wrong number of arguments gives `IntegerReverse::argb`. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `IntegerReverse[n, b, len]` is `FromDigits[Reverse[IntegerDigits[n, b, len]], b]`, with the sign of `n` kept. The base `b` is 10 unless it is given.
- Reversing twice gives back `n` only when `n` does not end in a zero digit, or when `len` is given.
- The base must be a machine integer of at least 2. A symbolic `n` stays unevaluated.
- See also `IntegerDigits`, `FromDigits`, `Reverse`.
