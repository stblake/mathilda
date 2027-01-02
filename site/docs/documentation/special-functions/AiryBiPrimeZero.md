# AiryBiPrimeZero

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AiryBiPrimeZero[k]`**

The k-th zero of AiryBiPrime\[x\] (k = 1, 2, ...), a negative real. Symbolic for an exact k; N gives the value at any precision.

**`AiryBiPrimeZero[k, x0]`**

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
In[3]:= N[AiryBiPrimeZero[1]]
Out[3]= -2.29444

In[4]:= N[AiryBiPrimeZero[{1, 2, 3}]]
Out[4]= {-2.29444, -4.07316, -5.5124}

In[5]:= N[AiryBiPrimeZero[1], 30]
Out[5]= -2.29443968261412324662245867377
```

It is a zero of the derivative

```mathematica
In[6]:= AiryBiPrime[N[AiryBiPrimeZero[2], 30]] // Chop[#, 10^-28] &
Out[6]= 0
```

The second zero below -5

```mathematica
In[7]:= N[AiryBiPrimeZero[2, -5]]
Out[7]= -6.78129
```

Exact calls stay symbolic

```mathematica
In[8]:= AiryBiPrimeZero[2]
Out[8]= AiryBiPrimeZero[2]
```

The first minimum of AiryBi to the left of the origin

```mathematica
In[9]:= AiryBi[N[AiryBiPrimeZero[1]]]
Out[9]= -0.454944
```

```mathematica
In[10]:= FindMinimum[AiryBi[x], {x, -2.2}]
Out[10]= {-0.454944, {x -> -2.29444}}

In[11]:= N[AiryBiPrimeZero[1000]]
Out[11]= -281.032
```

The leading asymptotic term

```mathematica
In[12]:= -(3 Pi (4 1000 - 1)/8.)^(2/3)
Out[12]= -281.032
```

## Implementation notes

**Algorithm.** `builtin_airyzero` is shared by the four Airy zero heads and always leaves the exact call as it is. Nothing is evaluated without `N`. The numeric value is computed by `az_numeric`, which `N` calls with the requested precision:

1. Machine precision uses Arb's Airy zero routine, `flint_num_airy_zero`.
2. Up to 512 bits and for `k <= 64`, a cached table of zeros (`az_table_zero`).
3. Up to 512 bits and larger `k`, Newton's method on the phase function of the Airy pair (`az_phase_zero`). Its starting point is the asymptotic expansion in `3 Pi (4 k - c)/8`, and the result is certified with error bounds.
4. Higher precision uses Arb again. An index of `2^62` or more uses the asymptotic expansion alone (`az_asymptotic`), up to about 740 bits.

With a second argument `x0`, `az_below_x0` finds how many zeros lie above `x0` and adds that number to `k`.

For the derivative the phase function is that of the pair `Ai'`, `Bi'`, and the constant `c` is 1 where `AiryBi` has 3.

**Data structures.** Arb balls with `mpfr` results. Exact calls are plain expressions.

**Complexity / limits.** The cost does not grow with the index. Only the real zeros are found. `NHoldFirst` keeps `N` from turning the index into `1.`. There is no compiled kernel for arrays or `Compile[]`; a list of indices is threaded over. Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [AiryAiZero](../../special-functions/AiryAiZero/), [AiryAiPrimeZero](../../special-functions/AiryAiPrimeZero/), [AiryBiZero](../../special-functions/AiryBiZero/), [AiryAi](../../special-functions/AiryAi/), [AiryAiPrime](../../special-functions/AiryAiPrime/), [AiryBi](../../special-functions/AiryBi/), [AiryBiPrime](../../special-functions/AiryBiPrime/), [N](../../arithmetic/N/)

- NIST DLMF, §9.9 (zeros of the Airy functions).
- Source: [`src/special_functions/airyzero.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/airyzero.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

`AiryBiPrimeZero[k]` is the `k`-th zero of `AiryBiPrime` on the negative real axis, counted from the origin. These are the points where `AiryBi` has its maxima and minima. `AiryBiPrimeZero[k, x0]` is the `k`-th zero that is less than `x0`.

- An exact call stays symbolic; it is an exact name for the number. Use `N` for the value.
- The index must be an exact positive integer. `1.` is not accepted as an index.
- All these zeros are real, simple and negative.
- `AiryBiPrime` has further zeros in the complex plane, near the rays `Arg[z] = Pi/3` and `-Pi/3`. They are not covered by this function.
- See also: `AiryBiPrime`, `AiryBiZero`, `AiryAiPrimeZero`.
