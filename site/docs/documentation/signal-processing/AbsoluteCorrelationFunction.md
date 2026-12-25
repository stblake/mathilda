# AbsoluteCorrelationFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbsoluteCorrelationFunction[data, hspec]`**

gives (1/n) Sum\[x\[t+h\] x\[t\]\], the autocorrelation of data without removing its mean, at the lags hspec.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The mean is not removed: (1/n) Sum[x[t+h] x[t]]

```mathematica
In[1]:= AbsoluteCorrelationFunction[{1., 2., 3., 4., 5.}, {3}]
Out[1]= {11.0, 8.0, 5.2, 2.8}
```

A single lag gives a number; lag 0 is the mean square

```mathematica
In[2]:= AbsoluteCorrelationFunction[{1, 1, 1, 1}, 0]
Out[2]= 1.0
```

Symmetric in the lag

```mathematica
In[3]:= AbsoluteCorrelationFunction[{1., 2., 3., 4., 5.}, {-2, 2}]
Out[3]= {5.2, 8.0, 11.0, 8.0, 5.2}
```

Lag 1 written out

```mathematica
In[4]:= d = {1., 2., 3., 4., 5.}; Total[Most[d] Rest[d]]/Length[d] == AbsoluteCorrelationFunction[d, 1]
Out[4]= True
```

On centred data it is the autocovariance

```mathematica
In[5]:= AbsoluteCorrelationFunction[d - Mean[d], {2}] == CovarianceFunction[d, {2}]
Out[5]= True
```

An NDArray in gives an NDArray out

```mathematica
In[6]:= AbsoluteCorrelationFunction[NDArray[d], {2}]
Out[6]= NDArray[{11.0, 8.0, 5.2}]
```

A lag list lowers inside Compile

```mathematica
In[7]:= cac = Compile[{{v, _Real, 1}}, AbsoluteCorrelationFunction[v, {2}]]; cac[d]
Out[7]= {11.0, 8.0, 5.2}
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

**Algorithm.** `builtin_absolute_correlation_function` calls the shared `corr_impl` with kind `CF_ABS`: no mean is subtracted, so the answer is `(1/n) Σ x[t+h] x[t]`. `parse_lags` turns the lag spec (`h`, `{hmax}`, `{hmin, hmax}` or `{hmin, hmax, dh}`) into a list, remembering whether it was a single lag. The data is ingested as a real vector and copied into a (centred, where the kind requires) buffer `d`. Only lags `0 … hmax` are computed, with `hmax` the largest `|lag|` capped at `n - 1`: a negative lag reads its positive twin, and a lag of `n` or more reads 0. The routine then chooses by cost. With fewer than 32 lags, or when `(hmax + 1) n` is below a weighted FFT cost, it uses direct inner products: `sig_autocorr` blocks the samples in 4096-element tiles so each tile is reused for every lag, and sums with the four-accumulator `sig_dot`. Otherwise it takes the Wiener–Khinchin route: zero-pad to `sig_fft_good_size(2n - 1)` (which avoids circular wrap-around), `sig_fft_r2c`, form `|X|^2`, `sig_fft_c2r`, and scale by `1/(nfft · n)`. Both routes divide by `n`, the biased estimator.

**Data structures.** The centred copy `d`, an `acov` array of `hmax + 1` doubles, and FFT scratch from `sig_fft_alloc` on the transform route. A single lag returns one `Real`; a lag list goes through `sig_emit_vec` in the data's presentation (`NDArray` in, `NDArray` out). `Compile[]` row `ak` (result type `'R'`, rank 1) covers the lag-list form only, since a scalar answer is not an array.

**Complexity / limits.** `O(n · hmax)` direct, or `O(n log n)` by FFT, whichever is predicted cheaper. Real vectors in machine precision only. A complex or symbolic element leaves the call unevaluated, and a malformed lag spec gives `::lag`. Only the data forms are implemented; the random-process forms are not.

**Attributes:** `Protected`.

## References

**See also:** [CovarianceFunction](../../signal-processing/CovarianceFunction/), [CorrelationFunction](../../signal-processing/CorrelationFunction/)

- G. E. P. Box, G. M. Jenkins, G. C. Reinsel and G. M. Ljung, *Time Series Analysis: Forecasting and Control*, 5th ed. (Wiley, 2015), §2.1 (the sample autocovariance and autocorrelation functions).
- D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications* (Cambridge University Press, 1993), §6.3 (the biased autocovariance estimator and its computation by FFT).
- Source: [`src/signal/corrfn.c`](https://github.com/stblake/mathilda/blob/main/src/signal/corrfn.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

### Notes

- `AbsoluteCorrelationFunction[x, h]` is `(1/n) Sum[x[t+h] x[t]]`, the biased raw
  autocorrelation. It equals MATLAB's `xcorr(x, 'biased')` at nonnegative lags and
  `numpy.correlate(x, x, 'full')/n` on the nonnegative half.
- Lags are `h`, `{hmax}`, `{hmin, hmax}` or `{hmin, hmax, dh}`. A negative lag equals its
  positive twin, and a lag of `n` or more is 0.
- Real data, machine precision; only the data forms are implemented. A lag list compiles, a
  single lag does not.
