# PolynomialDeconvolve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolynomialDeconvolve[b, a]`**

divides the polynomial b by a, both as coefficient lists in descending powers: {q, r} with b equal to the product of a and q, plus r (scipy.signal.deconvolve, MATLAB deconv). r has Length\[b\] entries. Machine precision.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Dividing t^2 + 5 t + 6 by t + 2 gives t + 3 and a zero remainder

```mathematica
In[1]:= PolynomialDeconvolve[{1, 5, 6}, {1, 2}]
Out[1]= {{1.0, 3.0}, {0.0, 0.0, 0.0}}
```

The factorisation t^3 + 1 = (t + 1)(t^2 - t + 1)

```mathematica
In[2]:= PolynomialDeconvolve[{1, 0, 0, 1}, {1, 1}]
Out[2]= {{1.0, -1.0, 1.0}, {0.0, 0.0, 0.0, 0.0}}
```

The remainder has Length[b] entries, leading zeros included

```mathematica
In[3]:= PolynomialDeconvolve[{1, 2, 3, 4}, {1, 1}]
Out[3]= {{1.0, 1.0, 2.0}, {0.0, 0.0, 0.0, 2.0}}
```

The same division in symbolic form

```mathematica
In[4]:= PolynomialQuotientRemainder[t^3 + 2 t^2 + 3 t + 4, t + 1, t]
Out[4]= {2 + t + t^2, 2}
```

Deconvolution undoes a full convolution

```mathematica
In[5]:= PolynomialDeconvolve[ListConvolve[{1, 2, 3}, {4, 5, 6, 7}, {1, -1}, 0], {1, 2, 3}]
Out[5]= {{4.0, 5.0, 6.0, 7.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}}
```

Reassembling a q + r gives back b

```mathematica
In[6]:= {q, r} = PolynomialDeconvolve[{2, 3, 4, 5}, {1, 2}]; ListConvolve[{1, 2}, q, {1, -1}, 0] + r
Out[6]= {2.0, 3.0, 4.0, 5.0}
```

A divisor longer than the dividend gives an empty quotient

```mathematica
In[7]:= PolynomialDeconvolve[{1., 1}, {1, 2, 3}]
Out[7]= {{}, {1.0, 1.0}}
```

Complex coefficients give a complex result

```mathematica
In[8]:= PolynomialDeconvolve[{1, I}, {1, -I}]
Out[8]= {{1.0}, {0.0, 0.0 + 2.0*I}}
```

## Algorithm

detrend.c — polynomial trend removal and polynomial division.

```text
  Detrend[x]                  remove the least-squares straight line
  Detrend[x, n]               remove the least-squares polynomial of degree
                              n (0: the mean)   (MATLAB detrend(x, n))
  Detrend[x, n, {b1, b2, ...}] fit each segment [1, b1), [b1, b2), ... on
                              its own (scipy.signal.detrend's bp: the
                              breakpoints are 1-based positions)
  PolynomialDeconvolve[b, a]  {q, r} with b == ListConvolve-style
                              polynomial product a q + r (descending
                              coefficients; r has Length[b] entries),
                              scipy.signal.deconvolve / MATLAB deconv
```

A matrix x is time x channels. Machine precision.

## Implementation notes

**Algorithm.** `builtin_polynomial_deconvolve` reads both coefficient lists with `sig_vector_cplx`. The divisor must be non-empty with a nonzero leading coefficient (`::div`). The quotient has `nq = nb - na + 1` terms (0 if negative). For real coefficients it is computed by long division, `q[k] = b[k]/a0 - Σ_{i>=1} (a[i]/a0) q[k-i]`, with the sum taken from the highest index down. This is exactly the arithmetic of `scipy.signal.deconvolve`, which obtains `q` as the impulse response of `b/a` through `lfilter`: the transposed-direct-form state chain unrolls to this recurrence. It costs `O(nq · na)` instead of `lfilter`'s `O(nq · nb)`. With complex coefficients the quotient is that impulse response, computed by `sig_lfilter_run` on a unit impulse. The remainder is `r = b - a*q`, a full convolution evaluated term by term. It keeps all `nb` entries, leading zeros included, as scipy's does.

**Data structures.** Interleaved complex scratch for the coefficients, and two result buffers. Each is emitted by `sig_emit_vec` (packed when long, otherwise boxed), and the pair is returned as `{q, r}`.

**Complexity / limits.** `O(nq · na)` for the quotient and `O(nb · na)` for the remainder. Machine precision: exact coefficients are numericalised, and a symbolic coefficient leaves the call unevaluated (`PolynomialQuotientRemainder` handles exact and symbolic division). Long division by a divisor with large trailing roots amplifies rounding, as for any `deconv`. Not compiled: the two results have different lengths (exempt in `tools/compile_coverage.py`).

**Attributes:** `Protected`.

## References

- D. E. Knuth, *The Art of Computer Programming, Vol. 2: Seminumerical Algorithms*, 3rd ed. (Addison-Wesley, 1997), §4.6.1 (division of polynomials).
- Source: [`src/signal/detrend.c`](https://github.com/stblake/mathilda/blob/main/src/signal/detrend.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

### Notes

- `PolynomialDeconvolve[b, a]` is `scipy.signal.deconvolve(b, a)` and MATLAB's `deconv`. Both
  arguments are coefficient lists in **descending** powers. The answer `{q, r}` satisfies
  `b == ListConvolve[a, q, {1, -1}, 0] + r`, with `Length[q] = Length[b] - Length[a] + 1`
  and `Length[r] = Length[b]`.
- The quotient is the impulse response of `b/a`, computed in the same arithmetic as scipy's
  `lfilter` construction, so the rounding matches scipy's. The divisor's first coefficient
  must be nonzero (`::div`).
- Machine precision: exact input is numericalised, and a symbolic coefficient leaves the call
  unevaluated. For exact or symbolic division use `PolynomialQuotientRemainder`.
- Not compiled: the answer is two vectors of different lengths.
