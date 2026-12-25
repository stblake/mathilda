# RationalResample

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RationalResample[x, {p, q}]`**

resamples x by the rational factor p/q with a Kaiser-windowed (beta 5) anti-aliasing FIR, as scipy.signal.resample\_poly: the result has Ceiling\[Length\[x\] p/q\] samples. A matrix x is time x channels. Machine precision.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Two periods of a sine, 20 samples per period

```mathematica
In[1]:= s = N[Sin[2 Pi Range[0, 39]/20]];
```

The result has Ceiling[Length[s] p/q] samples

```mathematica
In[2]:= Length[RationalResample[s, {3, 2}]]
Out[2]= 60
```

Away from the edges the doubled-rate sine is accurate to a few thousandths

```mathematica
In[3]:= Max[Abs[RationalResample[s, {2, 1}][[11 ;; 70]] - N[Sin[2 Pi Range[10, 69]/40]]]]
Out[3]= 0.00313303
```

The zero-padded ends show as ringing at the edges, exactly as in scipy

```mathematica
In[4]:= RationalResample[{1., 2., 3., 4., 5., 6.}, {2, 1}]
Out[4]= {1.00052, 1.6578, 2.00103, 2.2985, 3.00155, 3.79482, 4.00207, 4.03634, 5.00259, 6.39838, 6.0031, 3.08748}
```

The factor is reduced by its gcd before the filter is designed

```mathematica
In[5]:= RationalResample[s, {4, 6}] == RationalResample[s, {2, 3}]
Out[5]= True
```

A factor of 1 returns the signal unchanged

```mathematica
In[6]:= RationalResample[s, {3, 3}] == s
Out[6]= True
```

A matrix is time x channels

```mathematica
In[7]:= Dimensions[RationalResample[Transpose[{s, -s}], {3, 2}]]
Out[7]= {60, 2}
```

The head lowers inside Compile

```mathematica
In[8]:= cr = Compile[{{v, _Real, 1}}, RationalResample[v, {3, 2}]]; Length[cr[s]]
Out[8]= 60
```

## Implementation notes

**Algorithm.** `builtin_rational_resample` is a port of `scipy.signal.resample_poly` with `window=('kaiser', 5.0)` and `padtype='constant'`. It reduces `p/q` by `gcd64` and returns a copy of the signal for a factor of 1. Otherwise it designs the anti-aliasing filter: `half_len = 10 Max[p, q]`, `nh = 2 half_len + 1` taps, a Kaiser window from `sig_kaiser(nh, 5.0)`, and a windowed-sinc low-pass from `sig_firwin_core` with cutoff `1/Max[p, q]` of Nyquist. `sig_resample_poly_h` then reproduces scipy's alignment. It scales the taps by `p` and prepends `n_pre_pad = q - half_len mod q` zeros, so the filter delay is a whole number of output samples. It appends `n_post_pad` zeros until the polyphase output covers the requested range. Finally it runs `upfirdn_run` with the window `keep_from = (half_len + n_pre_pad)/q`, `keep_n = Ceiling[n p/q]`. Values agree with scipy's.

**Data structures.** A zero-padded tap array `H` handed to the polyphase engine (`PolyphaseFilter`'s `upfirdn_real` branch table). The signal is a `SigBuf`, time x channels, complex interleaved. The result goes through `sig_emit` in the input's presentation. `Compile[]` row `vk` (the rate pair is a literal). `sig_resample_poly_h` is shared with `Decimate`'s FIR method.

**Complexity / limits.** Filter design is `O(nh)`. Resampling costs about `nh/p ≈ 20 Max[p, q]/p` multiply-adds per output. A large, unreduced factor makes the filter long. MATLAB's `resample` uses a different filter, so values differ from it slightly. Machine precision.

**Attributes:** `Protected`.

## References

**See also:** [PolyphaseFilter](../../signal-processing/PolyphaseFilter/)

- J. F. Kaiser, *Nonrecursive digital filter design using the I0-sinh window function*, Proc. 1974 IEEE Int. Symp. Circuits and Systems, 20-23.
- R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983).
- Source: [`src/signal/resample.c`](https://github.com/stblake/mathilda/blob/main/src/signal/resample.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_resample.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_resample.c)

## Notes & additional examples

### Notes

- This is `scipy.signal.resample_poly(x, p, q)` with its defaults: the factor is reduced by its
  gcd; the anti-aliasing filter is a Kaiser-windowed (β = 5) low-pass FIR of
  `20 Max[p, q] + 1` taps with cutoff `1/Max[p, q]` (of Nyquist), scaled by `p`; the edges
  are zero-padded (`padtype='constant'`); the filter delay is removed so the output is
  aligned with the input. The values agree with scipy's.
- MATLAB's `resample` designs a different (least-squares) filter, so its values differ slightly.
- The work is one `PolyphaseFilter` pass, so the cost is about `20 Max[p, q]/p`
  multiply-adds per output sample.
- A matrix is time x channels; complex data gives a complex result. Machine precision.
- Surfaces: plain, packed and `NDArray` signals; compiles as `RationalResample[v, {p, q}]`.
- See also: `FourierResample` (periodic, spectral), `ArrayResample` (interpolation),
  `Decimate`.
