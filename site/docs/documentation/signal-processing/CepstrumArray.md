# CepstrumArray

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CepstrumArray[list]`**

gives the power cepstrum Abs\[InverseFourier\[Log\[Abs\[Fourier\[list\]\]^2\]\]\]^2 of list, with FourierParameters -\> {1, -1}. Machine precision.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The power cepstrum: Abs[InverseFourier[Log[Abs[Fourier[x]]^2]]]^2

```mathematica
In[1]:= CepstrumArray[{1., 2., 3., 4.}]
Out[1]= {6.43935, 0.647573, 0.209897, 0.647573}
```

An impulse with an echo of gain 1/2 after 3 samples

```mathematica
In[2]:= e = N[Join[{1, 0, 0, 1/2}, ConstantArray[0, 12]]];
```

The echo shows as a cepstral peak at quefrency 3 (position 4) and its mirror

```mathematica
In[3]:= Round[CepstrumArray[e], 0.001]
Out[3]= {0.0, 0.0, 0.0, 0.25, 0.0, 0.0, 0.016, 0.002, 0.0, 0.002, 0.016, 0.0, 0.0, 0.25, 0.0, 0.0}
```

Reading the echo delay off the largest nonzero-quefrency term

```mathematica
In[4]:= Ordering[Take[CepstrumArray[e], {2, 8}], -1]
Out[4]= {3}
```

The Fourier convention of both transforms can be changed

```mathematica
In[5]:= CepstrumArray[{1, 2, 3, 4}, FourierParameters -> {0, 1}]
Out[5]= {5.3019, 2.59029, 0.839589, 2.59029}
```

An NDArray signal gives an NDArray result

```mathematica
In[6]:= CepstrumArray[NDArray[{1., 2., 3., 4.}]]
Out[6]= NDArray[{6.43935, 0.647573, 0.209897, 0.647573}]
```

## Implementation notes

**Algorithm.** `builtin_cepstrum_array` takes the signal through `sig_buf_ingest` and an optional `FourierParameters` (default `{1, -1}`). It transforms the whole signal with `dft_b`, scales by `n^(-(1 - a)/2)`, replaces each bin by `Log[Abs[X]^2]` (with zero imaginary part), transforms back with the opposite sign, scales by `n^(-(1 + a)/2)` and returns the squared magnitudes.

**Data structures.** One interleaved complex buffer of `2n` doubles transformed in place twice, plus a scratch buffer for the `b`-gather; the real result is emitted by `sig_emit_vec` in the input's presentation.

**Complexity / limits.** Two FFTs: `O(n log n)`. A bin with zero power has no logarithm, so the builtin issues `CepstrumArray::zero` and returns unevaluated. Machine precision only; compiled through the `A_NDFNV` row `CepstrumArray` / `v`.

**Attributes:** `Protected`.

## References

- B. P. Bogert, M. J. R. Healy and J. W. Tukey, *The quefrency alanysis of time series for echoes: cepstrum, pseudo-autocovariance, cross-cepstrum and saphe cracking*, in M. Rosenblatt (ed.), *Time Series Analysis* (Wiley, 1963) 209-243.
- D. G. Childers, D. P. Skinner and R. C. Kemerait, *The cepstrum: a guide to processing*, Proc. IEEE **65** (1977) 1428-1443.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
- Source: [`src/signal/spectrum.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectrum.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_psd.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_psd.c)

## Notes & additional examples

### Notes

- The default `FourierParameters -> {1, -1}` applies to both transforms (forward unnormalised, inverse scaled by `1/n`). Position `k` is quefrency `k - 1` samples.
- A spectral bin that is exactly zero has no logarithm: `CepstrumArray::zero` is issued and the call stays unevaluated (for example a constant signal).
- The power cepstrum discards phase; for the invertible complex cepstrum (MATLAB `cceps`) use `ComplexCepstrum` and `InverseComplexCepstrum`.
- Machine precision; plain, packed and `NDArray` inputs agree bit for bit and the head compiles in `Compile[]`.
