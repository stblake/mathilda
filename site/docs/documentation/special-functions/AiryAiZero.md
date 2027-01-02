# AiryAiZero

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AiryAiZero[k]`**

The k-th zero of AiryAi\[x\] (k = 1, 2, ...), a negative real. Symbolic for an exact k; N gives the value at any precision.

**`AiryAiZero[k, x0]`**

The k-th zero less than x0.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= N[AiryAiZero[1]]
Out[1]= -2.33811

In[2]:= N[AiryAiZero[500], 30]
Out[2]= -177.009251046479206825466153442
```

### Applications (12)

```mathematica
In[3]:= N[AiryAiZero[1]]
Out[3]= -2.33811

In[4]:= N[AiryAiZero[{1, 2, 3}]]
Out[4]= {-2.33811, -4.08795, -5.52056}

In[5]:= N[AiryAiZero[1], 40]
Out[5]= -2.338107410459767038489197252446735440639
```

It is a zero

```mathematica
In[6]:= AiryAi[N[AiryAiZero[1], 30]] // Chop[#, 10^-28] &
Out[6]= 0
```

The first zero below -5

```mathematica
In[7]:= N[AiryAiZero[1, -5]]
Out[7]= -5.52056
```

Exact calls stay symbolic

```mathematica
In[8]:= AiryAiZero[5]
Out[8]= AiryAiZero[5]
```

```mathematica
In[9]:= N[AiryAiZero[1000]]
Out[9]= -281.032
```

The leading asymptotic term

```mathematica
In[10]:= -(3 Pi (4 1000 - 1)/8.)^(2/3)
Out[10]= -281.032
```

A very large index

```mathematica
In[11]:= N[AiryAiZero[10^25], 20]
Out[11]= -1.3046502079672287394*^17
```

```mathematica
In[12]:= z1 = N[AiryAiZero[1]]; NIntegrate[AiryAi[x]^2, {x, z1, 2, 15}]
Out[12]= 0.491697
```

The norm of a bound state in a linear potential

```mathematica
In[13]:= AiryAiPrime[z1]^2
Out[13]= 0.491697
```

Lowest level of a neutron bouncing in the Earth's gravity, in 10^-12 eV

```mathematica
In[14]:= -N[AiryAiZero[1]] (1.0545718*^-34^2 1.6749275*^-27 9.80665^2/2)^(1/3)/1.60217663*^-31
Out[14]= 1.40672
```

## Implementation notes

**Algorithm.** `builtin_airyzero` is shared by the four Airy zero heads and always leaves the exact call as it is. Nothing is evaluated without `N`. The numeric value is computed by `az_numeric`, which `N` calls with the requested precision:

1. Machine precision uses Arb's Airy zero routine, `flint_num_airy_zero`.
2. Up to 512 bits and for `k <= 64`, a cached table of zeros (`az_table_zero`).
3. Up to 512 bits and larger `k`, Newton's method on the phase function of the Airy pair (`az_phase_zero`). Its starting point is the asymptotic expansion in `3 Pi (4 k - c)/8`, and the result is certified with error bounds.
4. Higher precision uses Arb again. An index of `2^62` or more uses the asymptotic expansion alone (`az_asymptotic`), up to about 740 bits.

With a second argument `x0`, `az_below_x0` finds how many zeros lie above `x0` and adds that number to `k`.

**Data structures.** Arb balls with `mpfr` results. Exact calls are plain expressions.

**Complexity / limits.** The cost does not grow with the index, since no zeros are counted one by one. `NHoldFirst` keeps `N` from turning the index into `1.`. There is no compiled kernel for arrays or `Compile[]`; a list of indices is threaded over. Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [AiryAiPrimeZero](../../special-functions/AiryAiPrimeZero/), [AiryBiZero](../../special-functions/AiryBiZero/), [AiryBiPrimeZero](../../special-functions/AiryBiPrimeZero/), [AiryAi](../../special-functions/AiryAi/), [AiryAiPrime](../../special-functions/AiryAiPrime/), [AiryBi](../../special-functions/AiryBi/), [AiryBiPrime](../../special-functions/AiryBiPrime/), [N](../../arithmetic/N/)

- NIST DLMF, §9.9 (zeros of the Airy functions).
- Source: [`src/special_functions/airyzero.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/airyzero.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

`AiryAiZero[k]` is the `k`-th zero of `AiryAi` on the negative real axis, counted from the origin. `AiryAiZero[k, x0]` is the `k`-th zero that is less than `x0`.

- An exact call stays symbolic; it is an exact name for the number. Use `N` for the value.
- The index must be an exact positive integer. `1.` is not accepted as an index.
- All these zeros are real, simple and negative.
- The energy levels of a particle above a hard floor in a uniform field are proportional to these zeros.
- See also: `AiryAi`, `AiryAiPrimeZero`, `AiryBiZero`, `BesselJZero`.
