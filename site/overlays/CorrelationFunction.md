### Worked examples

```mathematica
In[1]:= CorrelationFunction[{1., 2., 3., 4., 5.}, {3}]  (* the sample autocorrelation at lags 0 to 3; lag 0 is 1 *)
```

```mathematica
In[1]:= CorrelationFunction[{1., -1., 1., -1., 1., -1.}, {4}]  (* an alternating sequence alternates in sign, damped by the 1/n divisor *)
```

```mathematica
In[1]:= CorrelationFunction[{1, 2, 3, 4, 5}, 2]  (* a single lag gives a number *)
```

```mathematica
In[1]:= ar = RecurrenceFilter[{{1, -0.8}, {1}}, N[Sin[1.7 Range[2000]^2]]];  (* a first-order autoregressive filter driven by an irregular sequence *)
```

```mathematica
In[1]:= Round[CorrelationFunction[ar, {4}], 0.01]  (* the autocorrelation decays roughly as 0.8^h *)
```

```mathematica
In[1]:= d = {1., 2., 3., 4., 5.}; CorrelationFunction[d, {3}] == CovarianceFunction[d, {3}]/CovarianceFunction[d, 0]  (* the autocovariance divided by its lag-0 value *)
```

```mathematica
In[1]:= CorrelationFunction[NDArray[d], {2}]  (* an NDArray in gives an NDArray out *)
```

```mathematica
In[1]:= ccr = Compile[{{v, _Real, 1}}, CorrelationFunction[v, {2}]]; ccr[d]  (* a lag list lowers inside Compile *)
```

### Notes

- `CorrelationFunction[x, hspec]` is `CovarianceFunction[x, hspec]/CovarianceFunction[x, 0]`:
  the biased sample autocorrelation. It matches statsmodels' `acf` and MATLAB's
  `xcov(x, 'coeff')` at nonnegative lags. Values lie in `[-1, 1]`.
- Lags are `h`, `{hmax}`, `{hmin, hmax}` or `{hmin, hmax, dh}`. A negative lag equals its
  positive twin, and a lag of `n` or more is 0.
- Constant data has no defined correlation: `::const`, and the call stays unevaluated.
- Real data, machine precision; only the data forms are implemented. A lag list compiles, a
  single lag does not.
