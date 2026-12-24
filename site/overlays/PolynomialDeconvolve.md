### Worked examples

```mathematica
In[1]:= PolynomialDeconvolve[{1, 5, 6}, {1, 2}]  (* dividing t^2 + 5 t + 6 by t + 2 gives t + 3 and a zero remainder *)
```

```mathematica
In[1]:= PolynomialDeconvolve[{1, 0, 0, 1}, {1, 1}]  (* the factorisation t^3 + 1 = (t + 1)(t^2 - t + 1) *)
```

```mathematica
In[1]:= PolynomialDeconvolve[{1, 2, 3, 4}, {1, 1}]  (* the remainder has Length[b] entries, leading zeros included *)
```

```mathematica
In[1]:= PolynomialQuotientRemainder[t^3 + 2 t^2 + 3 t + 4, t + 1, t]  (* the same division in symbolic form *)
```

```mathematica
In[1]:= PolynomialDeconvolve[ListConvolve[{1, 2, 3}, {4, 5, 6, 7}, {1, -1}, 0], {1, 2, 3}]  (* deconvolution undoes a full convolution *)
```

```mathematica
In[1]:= {q, r} = PolynomialDeconvolve[{2, 3, 4, 5}, {1, 2}]; ListConvolve[{1, 2}, q, {1, -1}, 0] + r  (* reassembling a q + r gives back b *)
```

```mathematica
In[1]:= PolynomialDeconvolve[{1., 1}, {1, 2, 3}]  (* a divisor longer than the dividend gives an empty quotient *)
```

```mathematica
In[1]:= PolynomialDeconvolve[{1, I}, {1, -I}]  (* complex coefficients give a complex result *)
```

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
