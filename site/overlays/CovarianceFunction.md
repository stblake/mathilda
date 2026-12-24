### Worked examples

```mathematica
In[1]:= CovarianceFunction[{1., 2., 3., 4., 5.}, {3}]  (* the biased sample autocovariance at lags 0 to 3 *)
```

```mathematica
In[1]:= CovarianceFunction[{1, 2, 3, 4, 5}, 1]  (* a single lag gives a number; exact data is numericalised *)
```

```mathematica
In[1]:= CovarianceFunction[{1., 2., 3., 4., 5.}, {-2, 2}]  (* a negative lag equals its positive twin *)
```

```mathematica
In[1]:= CovarianceFunction[{1., 2., 3., 4., 5.}, {0, 6, 2}]  (* a step dh; a lag of n or more is 0 *)
```

```mathematica
In[1]:= d = {1., 2., 3., 4., 5.}; {CovarianceFunction[d, 0], 4/5 Variance[d]}  (* lag 0 is the variance with divisor n, not n - 1 *)
```

```mathematica
In[1]:= CovarianceFunction[d, {3}] == AbsoluteCorrelationFunction[d - Mean[d], {3}]  (* the mean is removed first, then the products are averaged *)
```

```mathematica
In[1]:= CovarianceFunction[NDArray[d], {2}]  (* an NDArray in gives an NDArray out *)
```

```mathematica
In[1]:= ccv = Compile[{{v, _Real, 1}}, CovarianceFunction[v, {2}]]; ccv[d]  (* a lag list lowers inside Compile *)
```

### Notes

- `CovarianceFunction[x, h]` is `(1/n) Sum[(x[t+h] - mu)(x[t] - mu)]`, the **biased** sample
  autocovariance. It matches MATLAB's `xcov(x, 'biased')` at nonnegative lags and statsmodels'
  `acovf`. The `1/n` divisor keeps the sequence positive semidefinite.
- Lags: `h` gives one number; `{hmax}` gives lags `0 … hmax`; `{hmin, hmax}` and
  `{hmin, hmax, dh}` give a range.
- Only the data forms are implemented, for real vectors in machine precision; the forms taking
  a random process are not.
- Surfaces: plain, packed and `NDArray` input. A lag list compiles; a single lag, which
  answers a scalar, does not.
- See also: `CorrelationFunction`, `AbsoluteCorrelationFunction`, `ListCorrelate`, `Variance`.
