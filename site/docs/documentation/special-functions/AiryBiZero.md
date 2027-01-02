# AiryBiZero

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AiryBiZero[k]`**

The k-th zero of AiryBi\[x\] (k = 1, 2, ...), a negative real. Symbolic for an exact k; N gives the value at any precision.

**`AiryBiZero[k, x0]`**

The k-th zero less than x0.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= N[AiryAiZero[1]]
Out[1]= -2.33811

In[2]:= N[AiryAiZero[500], 30]
Out[2]= -177.009251046479206825466153442
```

### Applications (10)

```mathematica
In[3]:= N[AiryBiZero[1]]
Out[3]= -1.17371

In[4]:= N[AiryBiZero[{1, 2, 3}]]
Out[4]= {-1.17371, -3.27109, -4.83074}

In[5]:= N[AiryBiZero[1], 30]
Out[5]= -1.17371322270912792491997996247
```

It is a zero

```mathematica
In[6]:= AiryBi[N[AiryBiZero[2], 30]] // Chop[#, 10^-28] &
Out[6]= 0
```

The first zero below -5

```mathematica
In[7]:= N[AiryBiZero[1, -5]]
Out[7]= -6.16985
```

Exact calls stay symbolic

```mathematica
In[8]:= AiryBiZero[4]
Out[8]= AiryBiZero[4]
```

The same number by root finding

```mathematica
In[9]:= FindRoot[AiryBi[x], {x, -1.2}]
Out[9]= {x -> -1.17371}
```

```mathematica
In[10]:= N[AiryBiZero[1000]]
Out[10]= -280.938
```

The leading asymptotic term

```mathematica
In[11]:= -(3 Pi (4 1000 - 3)/8.)^(2/3)
Out[11]= -280.938
```

The zeros of the two Airy functions alternate

```mathematica
In[12]:= N[{AiryBiZero[2], AiryAiZero[1], AiryBiZero[1]}]
Out[12]= {-3.27109, -2.33811, -1.17371}
```

## Implementation notes

**Algorithm.** `builtin_airyzero` is shared by the four Airy zero heads and always leaves the exact call as it is. Nothing is evaluated without `N`. The numeric value is computed by `az_numeric`, which `N` calls with the requested precision:

1. Machine precision uses Arb's Airy zero routine, `flint_num_airy_zero`.
2. Up to 512 bits and for `k <= 64`, a cached table of zeros (`az_table_zero`).
3. Up to 512 bits and larger `k`, Newton's method on the phase function of the Airy pair (`az_phase_zero`). Its starting point is the asymptotic expansion in `3 Pi (4 k - c)/8`, and the result is certified with error bounds.
4. Higher precision uses Arb again. An index of `2^62` or more uses the asymptotic expansion alone (`az_asymptotic`), up to about 740 bits.

With a second argument `x0`, `az_below_x0` finds how many zeros lie above `x0` and adds that number to `k`.

`Ai` and `Bi` share one phase function, a quarter turn apart, so their zeros come from the same equation with a different right-hand side. The constant `c` is 3 for `AiryBi` and 1 for `AiryAi`.

**Data structures.** Arb balls with `mpfr` results. Exact calls are plain expressions.

**Complexity / limits.** The cost does not grow with the index. Only the real zeros are found. `NHoldFirst` keeps `N` from turning the index into `1.`. There is no compiled kernel for arrays or `Compile[]`; a list of indices is threaded over. Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [AiryAiZero](../../special-functions/AiryAiZero/), [AiryAiPrimeZero](../../special-functions/AiryAiPrimeZero/), [AiryBiPrimeZero](../../special-functions/AiryBiPrimeZero/), [AiryAi](../../special-functions/AiryAi/), [AiryAiPrime](../../special-functions/AiryAiPrime/), [AiryBi](../../special-functions/AiryBi/), [AiryBiPrime](../../special-functions/AiryBiPrime/), [N](../../arithmetic/N/)

- NIST DLMF, §9.9 (zeros of the Airy functions).
- Source: [`src/special_functions/airyzero.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/airyzero.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

`AiryBiZero[k]` is the `k`-th zero of `AiryBi` on the negative real axis, counted from the origin. `AiryBiZero[k, x0]` is the `k`-th zero that is less than `x0`.

- An exact call stays symbolic; it is an exact name for the number. Use `N` for the value.
- The index must be an exact positive integer. `1.` is not accepted as an index.
- All these zeros are real, simple and negative.
- `AiryBi` has further zeros in the complex plane, near the rays `Arg[z] = Pi/3` and `-Pi/3`. They are not covered by this function.
- See also: `AiryBi`, `AiryBiPrimeZero`, `AiryAiZero`.
