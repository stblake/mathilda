# Decimate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Decimate[list, q]`**

keeps every q-th sample after zero-phase anti-alias filtering with an order 8 Chebyshev type I filter (0.05 dB ripple, cutoff 0.8/q of Nyquist); Decimate\[list, q, n\] sets the order; Method -\> "FIR" uses a Hamming-window FIR of order 20 q instead.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Two periods of a sine, 20 samples per period

```mathematica
In[1]:= x = N[Sin[2 Pi Range[0, 39]/20]];
```

Zero-phase anti-alias filtering, then every 4th sample

```mathematica
In[2]:= Round[Decimate[x, 4], 0.0001]
Out[2]= {-0.0071, 0.9554, 0.5773, -0.58, -0.9484, -0.0006, 0.9597, 0.5727, -0.5703, -0.9469}
```

Plain Downsample keeps the raw samples, for comparison

```mathematica
In[3]:= Round[Downsample[x, 4], 0.0001]
Out[3]= {0.0, 0.9511, 0.5878, -0.5878, -0.9511, 0.0, 0.9511, 0.5878, -0.5878, -0.9511}
```

A Hamming-window FIR of order 20 q through the polyphase resampler

```mathematica
In[4]:= Round[Decimate[x, 4, Method -> "FIR"], 0.0001]
Out[4]= {0.1292, 0.9336, 0.5957, -0.592, -0.951, 0.0, 0.951, 0.592, -0.5957, -0.9336}
```

A third argument sets the filter order

```mathematica
In[5]:= Round[Decimate[x, 4, 4], 0.0001]
Out[5]= {0.0005, 0.9484, 0.5867, -0.5866, -0.9488, 0.0001, 0.9485, 0.5868, -0.5851, -0.9401}
```

A tone at 0.4 cycles per sample, above the new Nyquist rate of 0.125

```mathematica
In[6]:= hf = N[Cos[2 Pi 0.4 Range[0, 199]]];
```

The filter removes the tone; plain downsampling aliases it at full amplitude

```mathematica
In[7]:= {Max[Abs[Decimate[hf, 4][[10 ;; 40]]]], Max[Abs[Downsample[hf, 4]]]}
Out[7]= {0.0111366, 1.0}
```

The result has Ceiling[n/q] samples, starting with the first

```mathematica
In[8]:= Length[Decimate[Range[100.], 3]]
Out[8]= 34
```

The head lowers inside Compile with the same answer

```mathematica
In[9]:= cdm = Compile[{{v, _Real, 1}}, Decimate[v, 4]]; Round[cdm[x], 0.0001] == Round[Decimate[x, 4], 0.0001]
Out[9]= True
```

## Implementation notes

**Algorithm.** `builtin_decimate` is a port of `scipy.signal.decimate` with `zero_phase=True`.

- **IIR (default)** — the order `n` defaults to 8. The analog Chebyshev I prototype with 0.05 dB ripple (`sig_cheb1ap`) is moved to the prewarped cutoff `4 tan(π wn/2)` with `wn = 0.8/q` (`sig_lp2lp`), mapped by the bilinear transform at `fs = 2` in zero-pole-gain form (`sig_bilinear_zpk`), and paired into sections by `sig_zpk2sos`. These are scipy's `cheby1(n, 0.05, 0.8/q, output='sos')` steps. `sig_sosfilt_zi` gives the sections' steady state. The padding length is scipy's `sosfiltfilt` default, `3 (2 ns + 1 - min(#(b2 == 0), #(a2 == 0)))`. Each channel, and each part of complex data, is filtered forward and backward in place by `sig_sosfiltfilt_line`. Every `q`-th row is then copied out.
- **FIR** (`Method -> "FIR"`) — a Hamming window of `n + 1 = 20 q + 1` taps (by default), a windowed-sinc low-pass at `1/q` from `sig_firwin_core`, then `sig_resample_poly_h(x, 1, q, h)`: the polyphase engine of `RationalResample`, with the delay removed.

**Data structures.** A design in zero-pole-gain (`SigZPK`), then an `ns x 6` section matrix with a `2 ns` state vector. A full-length working copy of the signal is filtered in place at stride `nch`. The output is `Ceiling[n/q]` rows, emitted by `sig_emit` in the input's presentation. `Compile[]` rows `vi`, `vii`, `vik`.

**Complexity / limits.** IIR costs `O(n · ns)` per channel for the two passes plus an `O(order^2)` design. FIR uses all `20 q + 1` taps for each output (upsampling by 1 leaves a single polyphase branch), so it costs about 20 multiply-adds per input sample. A signal not longer than the padding gives `::len`; a non-positive factor gives `::fac`. Large `q` is better done in stages, as with scipy. Machine precision.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), ch. 4 (downsampling with anti-alias filtering) and ch. 7 (Chebyshev design by the bilinear transformation).
- R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983).
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)

## Notes & additional examples

### Notes

- This is `scipy.signal.decimate(x, q)` (and MATLAB's `decimate`): by default an order-8
  Chebyshev type I low-pass with 0.05 dB ripple and cutoff `0.8/q` of Nyquist, designed as
  second-order sections and applied forward and backward (`sosfiltfilt`, odd padding), then
  every `q`-th sample. The values agree with scipy's.
- `Decimate[x, q, n]` sets the order. `Method -> "FIR"` uses `firwin(n + 1, 1/q)` with a
  Hamming window (`n = 20 q` by default) run through `RationalResample`'s polyphase engine.
- The IIR method pads by three times the filter length; a signal not longer than that gives
  `::len`. For large `q` scipy and MATLAB recommend decimating in stages.
- A matrix is time x channels; complex data is filtered part by part. Machine precision.
- Surfaces: plain, packed and `NDArray` input; compiles as `Decimate[v, q]`, `[v, q, n]`
  and with the `Method` rule.
