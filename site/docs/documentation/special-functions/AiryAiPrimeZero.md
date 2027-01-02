# AiryAiPrimeZero

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AiryAiPrimeZero[k]`**

The k-th zero of AiryAiPrime\[x\] (k = 1, 2, ...), a negative real. Symbolic for an exact k; N gives the value at any precision.

**`AiryAiPrimeZero[k, x0]`**

The k-th zero less than x0.

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= N[AiryAiZero[1]]
Out[1]= -2.33811

In[2]:= N[AiryAiZero[500], 30]
Out[2]= -177.009251046479206825466153442
```

### Applications (11)

```mathematica
In[3]:= N[AiryAiPrimeZero[1]]
Out[3]= -1.01879

In[4]:= N[AiryAiPrimeZero[{1, 2, 3}]]
Out[4]= {-1.01879, -3.2482, -4.8201}

In[5]:= N[AiryAiPrimeZero[1], 30]
Out[5]= -1.01879297164747108901732478340
```

It is a zero of the derivative

```mathematica
In[6]:= AiryAiPrime[N[AiryAiPrimeZero[2], 30]] // Chop[#, 10^-28] &
Out[6]= 0
```

The first zero below -5

```mathematica
In[7]:= N[AiryAiPrimeZero[1, -5]]
Out[7]= -6.16331
```

Exact calls stay symbolic

```mathematica
In[8]:= AiryAiPrimeZero[3]
Out[8]= AiryAiPrimeZero[3]
```

The largest value AiryAi takes on the real line

```mathematica
In[9]:= AiryAi[N[AiryAiPrimeZero[1]]]
Out[9]= 0.535657
```

```mathematica
In[10]:= FindMaximum[AiryAi[x], {x, -1}]
Out[10]= {0.535657, {x -> -1.01879}}

In[11]:= N[AiryAiPrimeZero[1000]]
Out[11]= -280.938
```

The leading asymptotic term

```mathematica
In[12]:= -(3 Pi (4 1000 - 3)/8.)^(2/3)
Out[12]= -280.938
```

The zeros of the function and of its derivative alternate

```mathematica
In[13]:= N[AiryAiZero[1]] < N[AiryAiPrimeZero[1]]
Out[13]= True
```

## Implementation notes

**Algorithm.** `builtin_airyzero` is shared by the four Airy zero heads and always leaves the exact call as it is. Nothing is evaluated without `N`. The numeric value is computed by `az_numeric`, which `N` calls with the requested precision:

1. Machine precision uses Arb's Airy zero routine, `flint_num_airy_zero`.
2. Up to 512 bits and for `k <= 64`, a cached table of zeros (`az_table_zero`).
3. Up to 512 bits and larger `k`, Newton's method on the phase function of the Airy pair (`az_phase_zero`). Its starting point is the asymptotic expansion in `3 Pi (4 k - c)/8`, and the result is certified with error bounds.
4. Higher precision uses Arb again. An index of `2^62` or more uses the asymptotic expansion alone (`az_asymptotic`), up to about 740 bits.

With a second argument `x0`, `az_below_x0` finds how many zeros lie above `x0` and adds that number to `k`.

For the derivative the phase function is that of the pair `Ai'`, `Bi'`, and the constant `c` is 3 where `AiryAi` has 1.

**Data structures.** Arb balls with `mpfr` results. Exact calls are plain expressions.

**Complexity / limits.** The cost does not grow with the index, since no zeros are counted one by one. `NHoldFirst` keeps `N` from turning the index into `1.`. There is no compiled kernel for arrays or `Compile[]`; a list of indices is threaded over. Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [AiryAiZero](../../special-functions/AiryAiZero/), [AiryBiZero](../../special-functions/AiryBiZero/), [AiryBiPrimeZero](../../special-functions/AiryBiPrimeZero/), [AiryAi](../../special-functions/AiryAi/), [AiryAiPrime](../../special-functions/AiryAiPrime/), [AiryBi](../../special-functions/AiryBi/), [AiryBiPrime](../../special-functions/AiryBiPrime/), [N](../../arithmetic/N/)

- NIST DLMF, §9.9 (zeros of the Airy functions).
- Source: [`src/special_functions/airyzero.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/airyzero.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

`AiryAiPrimeZero[k]` is the `k`-th zero of `AiryAiPrime` on the negative real axis, counted from the origin. These are the points where `AiryAi` has its maxima and minima. `AiryAiPrimeZero[k, x0]` is the `k`-th zero that is less than `x0`.

- An exact call stays symbolic; it is an exact name for the number. Use `N` for the value.
- The index must be an exact positive integer. `1.` is not accepted as an index.
- All these zeros are real, simple and negative.
- The even states of a particle in the potential `Abs[x]` have energies proportional to these zeros, and the odd states to those of `AiryAi`.
- See also: `AiryAiPrime`, `AiryAiZero`, `AiryBiPrimeZero`.
