### Worked examples

```mathematica
In[1]:= AbsoluteCorrelationFunction[{1., 2., 3., 4., 5.}, {3}]  (* the mean is not removed: (1/n) Sum[x[t+h] x[t]] *)
```

```mathematica
In[1]:= AbsoluteCorrelationFunction[{1, 1, 1, 1}, 0]  (* a single lag gives a number; lag 0 is the mean square *)
```

```mathematica
In[1]:= AbsoluteCorrelationFunction[{1., 2., 3., 4., 5.}, {-2, 2}]  (* symmetric in the lag *)
```

```mathematica
In[1]:= d = {1., 2., 3., 4., 5.}; Total[Most[d] Rest[d]]/Length[d] == AbsoluteCorrelationFunction[d, 1]  (* lag 1 written out *)
```

```mathematica
In[1]:= AbsoluteCorrelationFunction[d - Mean[d], {2}] == CovarianceFunction[d, {2}]  (* on centred data it is the autocovariance *)
```

```mathematica
In[1]:= AbsoluteCorrelationFunction[NDArray[d], {2}]  (* an NDArray in gives an NDArray out *)
```

```mathematica
In[1]:= cac = Compile[{{v, _Real, 1}}, AbsoluteCorrelationFunction[v, {2}]]; cac[d]  (* a lag list lowers inside Compile *)
```

### Notes

- `AbsoluteCorrelationFunction[x, h]` is `(1/n) Sum[x[t+h] x[t]]`, the biased raw
  autocorrelation. It equals MATLAB's `xcorr(x, 'biased')` at nonnegative lags and
  `numpy.correlate(x, x, 'full')/n` on the nonnegative half.
- Lags are `h`, `{hmax}`, `{hmin, hmax}` or `{hmin, hmax, dh}`. A negative lag equals its
  positive twin, and a lag of `n` or more is 0.
- Real data, machine precision; only the data forms are implemented. A lag list compiles, a
  single lag does not.
