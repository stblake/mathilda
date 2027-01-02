# CatalanNumber

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CatalanNumber[n]`**

gives the nth Catalan number Binomial\[2n, n\]/(n + 1). Other numbers use the continuation 4^n Gamma\[n + 1/2\]/(Sqrt\[Pi\] Gamma\[n + 2\]); CatalanNumber\[-1\] is -1/2 and it is 0 at the other negative integers. Listable, NumericFunction.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Binomial[10, 5]/6

```mathematica
In[1]:= CatalanNumber[5]
Out[1]= 42
```

```mathematica
In[2]:= Table[CatalanNumber[n], {n, 0, 10}]
Out[2]= {1, 1, 2, 5, 14, 42, 132, 429, 1430, 4862, 16796}
```

Threads over lists

```mathematica
In[3]:= CatalanNumber[{3, 6, 9}]
Out[3]= {5, 132, 4862}
```

Exact at any size

```mathematica
In[4]:= CatalanNumber[60]
Out[4]= 1583850964596120042686772779038896
```

Other exact numbers use the Gamma function continuation

```mathematica
In[5]:= CatalanNumber[1/2]
Out[5]= 8/(3 Pi)
```

```mathematica
In[6]:= CatalanNumber[2.5]
Out[6]= 3.10428
```

Negative integers

```mathematica
In[7]:= {CatalanNumber[-1], CatalanNumber[-2]}
Out[7]= {-1/2, 0}
```

The convolution recurrence

```mathematica
In[8]:= Table[CatalanNumber[n + 1] == Sum[CatalanNumber[k] CatalanNumber[n - k], {k, 0, n}], {n, 0, 6}]
Out[8]= {True, True, True, True, True, True, True}
```

The generating function has Catalan numbers as coefficients

```mathematica
In[9]:= Series[(1 - Sqrt[1 - 4 x])/(2 x), {x, 0, 5}]
Out[9]= 1 + x + 2 x^2 + 5 x^3 + 14 x^4 + 42 x^5 + O[x]^6
```

A symbolic index stays as it is

```mathematica
In[10]:= CatalanNumber[n]
Out[10]= CatalanNumber[n]
```

## Implementation notes

**Algorithm.** `builtin_catalannumber` has three paths. An integer goes first to `ndint_catalan_i64` in `src/ndinteger.c`, which runs the recurrence `C(k+1) = C(k) · 2(2k+1)/(k+2)` in 64-bit integers; the division is exact at every step. That covers `n <= 35`, and the integers below -1, where the value is 0. The value at -1 is returned as the exact rational -1/2. A larger integer uses GMP: `mpz_bin_uiui` gives `Binomial[2n, n]`, and `mpz_divexact_ui` divides by `n + 1`.

A rational, real, arbitrary-precision or complex argument is substituted into `4^n Gamma[n + 1/2]/(Sqrt[Pi] Gamma[n + 2])`, and the evaluator does the rest. The precision of the result is that of `Gamma` at the argument. An exact half-integer therefore gives an exact value with `Pi` in it.

**Data structures.** The same 64-bit helper is registered as an element kernel, so packed arrays, `NDArray` arguments and `Compile[]` give the same integers as the scalar call.

**Complexity / limits.** The 64-bit path takes `O(n)` multiplications with `n <= 35`. The exact path stops at `n = 2^30 - 1`; beyond that the call stays unevaluated. A symbolic argument also stays unevaluated. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `CatalanNumber[n]` is `Binomial[2n, n]/(n + 1)`. It counts, among other things, the balanced strings of `n` pairs of brackets, the binary trees with `n` nodes, and the triangulations of a polygon with `n + 2` sides.
- For a number that is not a nonnegative integer the value is `4^n Gamma[n + 1/2]/(Sqrt[Pi] Gamma[n + 2])`. This is 0 at the integers below -1, and the limit -1/2 is used at -1.
- See also `Binomial`, `Gamma`, `Subfactorial`, `StirlingS2`.
