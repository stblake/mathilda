# CovarianceFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CovarianceFunction[data, hspec]`**

gives the sample autocovariance (1/n) Sum\[(x\[t+h\] - mu) (x\[t\] - mu)\] of data at the lags hspec: h, {hmax}, {hmin, hmax} or {hmin, hmax, dh}.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The biased sample autocovariance at lags 0 to 3

```mathematica
In[1]:= CovarianceFunction[{1., 2., 3., 4., 5.}, {3}]
Out[1]= {2.0, 0.8, -0.2, -0.8}
```

A single lag gives a number; exact data is numericalised

```mathematica
In[2]:= CovarianceFunction[{1, 2, 3, 4, 5}, 1]
Out[2]= 0.8
```

A negative lag equals its positive twin

```mathematica
In[3]:= CovarianceFunction[{1., 2., 3., 4., 5.}, {-2, 2}]
Out[3]= {-0.2, 0.8, 2.0, 0.8, -0.2}
```

A step dh; a lag of n or more is 0

```mathematica
In[4]:= CovarianceFunction[{1., 2., 3., 4., 5.}, {0, 6, 2}]
Out[4]= {2.0, -0.2, -0.8, 0.0}
```

Lag 0 is the variance with divisor n, not n - 1

```mathematica
In[5]:= d = {1., 2., 3., 4., 5.}; {CovarianceFunction[d, 0], 4/5 Variance[d]}
Out[5]= {2.0, 2.0}
```

The mean is removed first, then the products are averaged

```mathematica
In[6]:= CovarianceFunction[d, {3}] == AbsoluteCorrelationFunction[d - Mean[d], {3}]
Out[6]= True
```

An NDArray in gives an NDArray out

```mathematica
In[7]:= CovarianceFunction[NDArray[d], {2}]
Out[7]= NDArray[{2.0, 0.8, -0.2}]
```

A lag list lowers inside Compile

```mathematica
In[8]:= ccv = Compile[{{v, _Real, 1}}, CovarianceFunction[v, {2}]]; ccv[d]
Out[8]= {2.0, 0.8, -0.2}
```

## Algorithm

corrfn.c — sample autocovariance / autocorrelation of data.

```text
  CovarianceFunction[x, hspec]          (1/n) Sum[(x[t+h] - mu)(x[t] - mu)]
  CorrelationFunction[x, hspec]         CovarianceFunction / its lag 0
  AbsoluteCorrelationFunction[x, hspec] (1/n) Sum[x[t+h] x[t]]
```

hspec: h (a single lag, giving a number), {hmax} (lags 0 .. hmax), {hmin, hmax} or {hmin, hmax, dh}. A negative lag equals its positive twin; a lag of n or more is 0. These are the biased estimators of MATLAB's xcov(x, 'biased') / xcorr(x, 'biased') and statsmodels' acovf/acf. Many lags are computed by one FFT (the Wiener-Khinchin route), few by direct sums. Real data, machine precision.

## Implementation notes

**Algorithm.** `builtin_covariance_function` calls the shared `corr_impl` with kind `CF_COV`: the mean `mu` is subtracted, and the answer is `acov[h] = (1/n) Σ (x[t+h] - mu)(x[t] - mu)`. `parse_lags` turns the lag spec (`h`, `{hmax}`, `{hmin, hmax}` or `{hmin, hmax, dh}`) into a list, remembering whether it was a single lag. The data is ingested as a real vector and copied into a (centred, where the kind requires) buffer `d`. Only lags `0 … hmax` are computed, with `hmax` the largest `|lag|` capped at `n - 1`: a negative lag reads its positive twin, and a lag of `n` or more reads 0. The routine then chooses by cost. With fewer than 32 lags, or when `(hmax + 1) n` is below a weighted FFT cost, it uses direct inner products: `sig_autocorr` blocks the samples in 4096-element tiles so each tile is reused for every lag, and sums with the four-accumulator `sig_dot`. Otherwise it takes the Wiener–Khinchin route: zero-pad to `sig_fft_good_size(2n - 1)` (which avoids circular wrap-around), `sig_fft_r2c`, form `|X|^2`, `sig_fft_c2r`, and scale by `1/(nfft · n)`. Both routes divide by `n`, the biased estimator.

**Data structures.** The centred copy `d`, an `acov` array of `hmax + 1` doubles, and FFT scratch from `sig_fft_alloc` on the transform route. A single lag returns one `Real`; a lag list goes through `sig_emit_vec` in the data's presentation (`NDArray` in, `NDArray` out). `Compile[]` row `ak` (result type `'R'`, rank 1) covers the lag-list form only, since a scalar answer is not an array.

**Complexity / limits.** `O(n · hmax)` direct, or `O(n log n)` by FFT, whichever is predicted cheaper. Real vectors in machine precision only. A complex or symbolic element leaves the call unevaluated, and a malformed lag spec gives `::lag`. Only the data forms are implemented; the random-process forms are not.

**Attributes:** `Protected`.

## References

**See also:** [CorrelationFunction](../../signal-processing/CorrelationFunction/), [AbsoluteCorrelationFunction](../../signal-processing/AbsoluteCorrelationFunction/)

- G. E. P. Box, G. M. Jenkins, G. C. Reinsel and G. M. Ljung, *Time Series Analysis: Forecasting and Control*, 5th ed. (Wiley, 2015), §2.1 (the sample autocovariance and autocorrelation functions).
- D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications* (Cambridge University Press, 1993), §6.3 (the biased autocovariance estimator and its computation by FFT).
- Source: [`src/signal/corrfn.c`](https://github.com/stblake/mathilda/blob/main/src/signal/corrfn.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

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
