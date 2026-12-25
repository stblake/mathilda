# CorrelationFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CorrelationFunction[data, hspec]`**

gives the sample autocorrelation of data (its autocovariance divided by the lag-0 value) at the lags hspec: h, {hmax}, {hmin, hmax} or {hmin, hmax, dh}.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The sample autocorrelation at lags 0 to 3; lag 0 is 1

```mathematica
In[1]:= CorrelationFunction[{1., 2., 3., 4., 5.}, {3}]
Out[1]= {1.0, 0.4, -0.1, -0.4}
```

An alternating sequence alternates in sign, damped by the 1/n divisor

```mathematica
In[2]:= CorrelationFunction[{1., -1., 1., -1., 1., -1.}, {4}]
Out[2]= {1.0, -0.833333, 0.666667, -0.5, 0.333333}
```

A single lag gives a number

```mathematica
In[3]:= CorrelationFunction[{1, 2, 3, 4, 5}, 2]
Out[3]= -0.1
```

A first-order autoregressive filter driven by an irregular sequence

```mathematica
In[4]:= ar = RecurrenceFilter[{{1, -0.8}, {1}}, N[Sin[1.7 Range[2000]^2]]];
```

The autocorrelation decays roughly as 0.8^h

```mathematica
In[5]:= Round[CorrelationFunction[ar, {4}], 0.01]
Out[5]= {1.0, 0.81, 0.66, 0.54, 0.43}
```

The autocovariance divided by its lag-0 value

```mathematica
In[6]:= d = {1., 2., 3., 4., 5.}; CorrelationFunction[d, {3}] == CovarianceFunction[d, {3}]/CovarianceFunction[d, 0]
Out[6]= True
```

An NDArray in gives an NDArray out

```mathematica
In[7]:= CorrelationFunction[NDArray[d], {2}]
Out[7]= NDArray[{1.0, 0.4, -0.1}]
```

A lag list lowers inside Compile

```mathematica
In[8]:= ccr = Compile[{{v, _Real, 1}}, CorrelationFunction[v, {2}]]; ccr[d]
Out[8]= {1.0, 0.4, -0.1}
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

**Algorithm.** `builtin_correlation_function` calls the shared `corr_impl` with kind `CF_CORR`: the mean is subtracted as for `CovarianceFunction`, and each lag is divided by `acov[0]`. `parse_lags` turns the lag spec (`h`, `{hmax}`, `{hmin, hmax}` or `{hmin, hmax, dh}`) into a list, remembering whether it was a single lag. The data is ingested as a real vector and copied into a (centred, where the kind requires) buffer `d`. Only lags `0 … hmax` are computed, with `hmax` the largest `|lag|` capped at `n - 1`: a negative lag reads its positive twin, and a lag of `n` or more reads 0. The routine then chooses by cost. With fewer than 32 lags, or when `(hmax + 1) n` is below a weighted FFT cost, it uses direct inner products: `sig_autocorr` blocks the samples in 4096-element tiles so each tile is reused for every lag, and sums with the four-accumulator `sig_dot`. Otherwise it takes the Wiener–Khinchin route: zero-pad to `sig_fft_good_size(2n - 1)` (which avoids circular wrap-around), `sig_fft_r2c`, form `|X|^2`, `sig_fft_c2r`, and scale by `1/(nfft · n)`. Both routes divide by `n`, the biased estimator. Constant data (`acov[0] == 0`) gives `::const` and the call stays unevaluated.

**Data structures.** The centred copy `d`, an `acov` array of `hmax + 1` doubles, and FFT scratch from `sig_fft_alloc` on the transform route. A single lag returns one `Real`; a lag list goes through `sig_emit_vec` in the data's presentation (`NDArray` in, `NDArray` out). `Compile[]` row `ak` (result type `'R'`, rank 1) covers the lag-list form only, since a scalar answer is not an array.

**Complexity / limits.** `O(n · hmax)` direct, or `O(n log n)` by FFT, whichever is predicted cheaper. Real vectors in machine precision only. A complex or symbolic element leaves the call unevaluated, and a malformed lag spec gives `::lag`. Only the data forms are implemented; the random-process forms are not.

**Attributes:** `Protected`.

## References

**See also:** [CovarianceFunction](../../signal-processing/CovarianceFunction/), [AbsoluteCorrelationFunction](../../signal-processing/AbsoluteCorrelationFunction/)

- G. E. P. Box, G. M. Jenkins, G. C. Reinsel and G. M. Ljung, *Time Series Analysis: Forecasting and Control*, 5th ed. (Wiley, 2015), §2.1 (the sample autocovariance and autocorrelation functions).
- D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications* (Cambridge University Press, 1993), §6.3 (the biased autocovariance estimator and its computation by FFT).
- Source: [`src/signal/corrfn.c`](https://github.com/stblake/mathilda/blob/main/src/signal/corrfn.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

### Notes

- `CorrelationFunction[x, hspec]` is `CovarianceFunction[x, hspec]/CovarianceFunction[x, 0]`:
  the biased sample autocorrelation. It matches statsmodels' `acf` and MATLAB's
  `xcov(x, 'coeff')` at nonnegative lags. Values lie in `[-1, 1]`.
- Lags are `h`, `{hmax}`, `{hmin, hmax}` or `{hmin, hmax, dh}`. A negative lag equals its
  positive twin, and a lag of `n` or more is 0.
- Constant data has no defined correlation: `::const`, and the call stays unevaluated.
- Real data, machine precision; only the data forms are implemented. A lag list compiles, a
  single lag does not.
