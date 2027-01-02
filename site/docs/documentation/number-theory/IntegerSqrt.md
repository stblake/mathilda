# IntegerSqrt

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IntegerSqrt[n]`**

gives Floor\[Sqrt\[n\]\] for a nonnegative number n, computed exactly (isqrt of Floor\[n\]). Listable; negative or symbolic n stays unevaluated.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The integer part of the square root

```mathematica
In[1]:= IntegerSqrt[17]
Out[1]= 4
```

Threads over lists

```mathematica
In[2]:= IntegerSqrt[{15, 16, 24, 25}]
Out[2]= {3, 4, 4, 5}
```

The first 21 digits of Sqrt[2]

```mathematica
In[3]:= IntegerSqrt[2 10^40]
Out[3]= 141421356237309504880
```

Exact, where rounding a machine square root would give 10^15

```mathematica
In[4]:= IntegerSqrt[10^30 - 1]
Out[4]= 999999999999999
```

A rational or real number is rounded down first

```mathematica
In[5]:= IntegerSqrt[50/3]
Out[5]= 4
```

```mathematica
In[6]:= IntegerSqrt[10.7]
Out[6]= 3

In[7]:= With[{n = 123456789}, IntegerSqrt[n]^2 <= n < (IntegerSqrt[n] + 1)^2]
Out[7]= True
```

A test for perfect squares

```mathematica
In[8]:= Select[Range[50], IntegerSqrt[#]^2 == # &]
Out[8]= {1, 4, 9, 16, 25, 36, 49}
```

Fermat factorisation: 90 is IntegerSqrt[8051] + 1

```mathematica
In[9]:= With[{n = 8051, a = 90}, {a - IntegerSqrt[a^2 - n], a + IntegerSqrt[a^2 - n]}]
Out[9]= {83, 97}
```

```mathematica
In[10]:= IntegerSqrt[0]
Out[10]= 0
```

Negative numbers are left alone

```mathematica
In[11]:= IntegerSqrt[-4]
Out[11]= IntegerSqrt[-4]
```

## Implementation notes

**Algorithm.** `builtin_integersqrt` passes a 64-bit integer to `ndint_isqrt_i64` in `src/ndinteger.c`. That takes the hardware square root of the number as a double, truncates it, and corrects it up or down by exact integer comparisons. The correction is needed because a double has 53 bits, and the estimate can be off by one for larger arguments. The root is capped at 3037000499, the largest integer whose square fits in 64 bits.

A larger integer uses `mpz_sqrt` from GMP. A rational number is first rounded down with `mpz_fdiv_q` and a machine real with `floor`; this does not change the answer, since `Floor[Sqrt[x]]` equals `Floor[Sqrt[Floor[x]]]` for every `x >= 0`.

**Data structures.** One integer. The 64-bit helper is also the element kernel for packed arrays, `NDArray` arguments and `Compile[]`, so the results are the same everywhere.

**Complexity / limits.** Constant time for 64-bit integers, and about the cost of a multiplication of that size in GMP. Negative, infinite, arbitrary-precision, irrational and symbolic arguments are left unevaluated. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `IntegerSqrt[n]` is `Floor[Sqrt[n]]`, computed in integers, so it cannot be wrong by one.
- The argument may be a nonnegative integer, rational or machine real. Negative numbers, exact irrational numbers such as `Pi`, and symbols stay unevaluated.
- See also `Sqrt`, `Floor`, `IntegerExponent`.
