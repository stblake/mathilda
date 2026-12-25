# LinearPredictionCoefficients

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LinearPredictionCoefficients[x, p]`**

gives {a, e}, the order-p linear predictor {1, a1, ..., ap} of x and its prediction error; Method -\> "Autocorrelation" (lpc, aryule; default), "Burg" (arburg) or "Covariance" (arcov).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A damped cosine, an exact AR(2) sequence

```mathematica
In[1]:= x = Table[0.9^t Cos[0.5 t], {t, 0, 63}];
```

The true predictor of that sequence

```mathematica
In[2]:= {1, -2 0.9 Cos[0.5], 0.81}
Out[2]= {1, -1.57965, 0.81}
```

The covariance method recovers it exactly, with zero error

```mathematica
In[3]:= Chop[LinearPredictionCoefficients[x, 2, Method -> "Covariance"]]
Out[3]= {{1.0, -1.57965, 0.81}, 0}
```

The default autocorrelation method windows the data, which biases a short record

```mathematica
In[4]:= LinearPredictionCoefficients[x, 2]
Out[4]= {{1.0, -1.0199, 0.403135}, 0.0184644}
```

The Burg method fits forward and backward prediction together, which pulls a damped record toward the unit circle

```mathematica
In[5]:= LinearPredictionCoefficients[x, 2, Method -> "Burg"]
Out[5]= {{1.0, -1.72644, 0.978202}, 0.000480414}
```

Keep the exact predictor

```mathematica
In[6]:= a = First[LinearPredictionCoefficients[x, 2, Method -> "Covariance"]];
```

The prediction-error filter whitens the sequence completely

```mathematica
In[7]:= Chop[Max[Abs[ListCorrelate[Reverse[a], x]]]]
Out[7]= 0
```

Two sinusoids need order 4; the predictor's roots sit on the unit circle

```mathematica
In[8]:= Round[LinearPredictionCoefficients[Table[Sin[0.3 t] + 0.1 Cos[2.1 t], {t, 0, 99}], 4, Method -> "Burg"], 0.0001]
Out[8]= {{1.0, -0.9118, 0.0908, -0.9116, 0.9999}, 0.0}
```

An NDArray signal is read from its buffer

```mathematica
In[9]:= LinearPredictionCoefficients[NDArray[x], 2] == LinearPredictionCoefficients[x, 2]
Out[9]= True
```

## Implementation notes

**Algorithm.** `builtin_linear_prediction_coefficients` strips `Method` with `options_extract` and reads the signal through `sig_buf_ingest(..., SIG_RANK1 | SIG_NONEMPTY)`. Then, by method:

1. **Autocorrelation** (default; MATLAB `lpc`/`aryule`): `sig_autocorr` forms the unnormalised lags `0..p`. It works in cache blocks of 4096 samples with BLAS-style dot products (`sig_dot`), one pass over memory for every lag. The lags are divided by `N` (the biased estimate), and the same `levinson` routine as `LevinsonDurbin` solves them.
2. **Burg** (MATLAB `arburg`): forward and backward error vectors start as the signal, with `E = |x|^2/N`. For each order the reflection coefficient `km = -2 <eb, ef'>/(|ef'|^2 + |eb|^2)` comes from the lagged pair, and both error vectors are updated in place and shrink by one sample. `a` is updated by the Levinson step and `E` by `(1 - km^2)`.
3. **Covariance** (MATLAB `arcov`): the `(N-p) x p` data matrix `X[i,j] = x[p+i-1-j]/Sqrt[N-p]` against `d[i] = x[p+i]/Sqrt[N-p]` is solved by Householder-QR least squares (`sig_lstsq`). Then `a = {1, -sol}` and `e = |d . (X a)|`.

**Data structures.** The borrowed or ingested signal buffer, plus `p + 1` lags for the autocorrelation method, two `N`-double error vectors for Burg, or the dense row-major `(N-p) x p` matrix (and a copy for the destructive QR) for the covariance method. The result `{a, e}` is a packed vector and a machine real.

**Complexity / limits.** Autocorrelation costs `O(N p + p^2)`, Burg `O(N p)`, and covariance `O((N-p) p^2)`. The signal must be longer than `p` (than `2 p` for `"Covariance"`), else `::len`. A rank-deficient covariance system declines, and an unknown `Method` gives `::optx`. Real machine-precision signals only. The `{vector, scalar}` result is recorded as not compilable in `tools/compile_coverage.py`.

**Attributes:** `Protected`.

## References

- J. Makhoul, *Linear prediction: A tutorial review*, Proc. IEEE **63** (1975) 561-580.
- J. P. Burg, *Maximum Entropy Spectral Analysis*, PhD thesis, Stanford University (1975).
- S. M. Kay, *Modern Spectral Estimation: Theory and Application* (Prentice Hall, 1988).
- Source: [`src/signal/sysid.c`](https://github.com/stblake/mathilda/blob/main/src/signal/sysid.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_sysid.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_sysid.c)

## Notes & additional examples

### Notes

- The result is `{a, e}`: `a = {1, a1, ..., ap}` is the prediction-error filter (`x[t] + a1 x[t-1] + ... + ap x[t-p]`) and `e` is the prediction-error power.
- `Method -> "Autocorrelation"` (default) applies `LevinsonDurbin` to the biased autocorrelation `Sum[x[t] x[t + l]]/n`, as MATLAB `lpc`/`aryule` do. `"Burg"` is MATLAB `arburg` and `"Covariance"` is MATLAB `arcov`, a least-squares fit over the `n - p` fully observed equations by Householder QR.
- The signal must be longer than `p` (than `2 p` for `"Covariance"`), else `::len`. An unknown method gives `::optx`.
- Machine precision only, from plain, packed or `NDArray` real vectors. The result pairs a vector with a scalar, so the head is not lowered in `Compile[]`.
