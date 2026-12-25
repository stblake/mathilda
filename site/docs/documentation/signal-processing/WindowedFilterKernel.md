# WindowedFilterKernel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WindowedFilterKernel[{"Lowpass" | "Highpass", wc} | {"Bandpass" | "Bandstop", {w1, w2}}, n, w]`**

gives the length-n windowed-sinc FIR kernel scaled to unit gain in its passband (firwin); w is any WindowSequence specification (default "Hamming").

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A 9-tap Hamming-windowed sinc lowpass

```mathematica
In[1]:= Round[WindowedFilterKernel[{"Lowpass", 1.0}, 9], 0.0001]
Out[1]= {-0.0052, 0.0034, 0.0836, 0.2479, 0.3405, 0.2479, 0.0836, 0.0034, -0.0052}
```

A lowpass kernel is scaled to unit gain at DC

```mathematica
In[2]:= Total[WindowedFilterKernel[{"Lowpass", 1.0}, 9]]
Out[2]= 1.0
```

A highpass kernel is scaled to unit gain at Nyquist

```mathematica
In[3]:= Total[WindowedFilterKernel[{"Highpass", 2.0}, 9] (-1)^Range[0, 8]]
Out[3]= 1.0
```

A 31-tap bandpass

```mathematica
In[4]:= h = WindowedFilterKernel[{"Bandpass", {1.0, 2.0}}, 31];
```

Unit gain at the band centre, small gain outside

```mathematica
In[5]:= Round[Abs[Total[h Exp[-I # Range[0, 30]]]] & /@ {0.2, 1.5, 2.8}, 0.0001]
Out[5]= {0.0045, 1.0, 0.0012}
```

A bandstop kernel, scaled to unit DC gain

```mathematica
In[6]:= Round[WindowedFilterKernel[{"Bandstop", {1.0, 2.0}}, 9], 0.0001]
Out[6]= {-0.012, 0.0103, 0.1544, -0.0201, 0.7349, -0.0201, 0.1544, 0.0103, -0.012}
```

Any WindowSequence specification as the window

```mathematica
In[7]:= Round[WindowedFilterKernel[{"Lowpass", 1.0}, 9, "Blackman"], 0.0001]
Out[7]= {0.0, 0.0012, 0.0591, 0.2487, 0.3821, 0.2487, 0.0591, 0.0012, 0.0}
```

A parametrised window: Kaiser with beta = 8.6

```mathematica
In[8]:= Round[WindowedFilterKernel[{"Lowpass", 1.0}, 9, {"Kaiser", 8.6}], 0.0001]
Out[8]= {-0.0001, 0.0012, 0.0591, 0.2488, 0.382, 0.2488, 0.0591, 0.0012, -0.0001}
```

An even length is allowed for lowpass and bandpass

```mathematica
In[9]:= Round[WindowedFilterKernel[{"Lowpass", 1.0}, 8], 0.0001]
Out[9]= {-0.0029, 0.0217, 0.1531, 0.328, 0.328, 0.1531, 0.0217, -0.0029}
```

## Implementation notes

**Algorithm.** `builtin_windowed_filter_kernel` parses `{"Lowpass" | "Highpass", wc}` or `{"Bandpass" | "Bandstop", {w1, w2}}` with `type_spec`, and requires an odd `n` for highpass and bandstop (`::odd`). The window comes from `window_sequence`, which evaluates `WindowSequence[w, n, "Symmetric"]`, so any specification that head accepts works (default `"Hamming"`, the 0.54/0.46 window of scipy). The band edges are expressed as fractions of Nyquist and grouped into passbands: `{0, wc}`, `{wc, 1}`, `{w1, w2}`, or `{0, w1}` and `{w2, 1}` for a bandstop. `sig_firwin_core` is scipy's `firwin`. For tap `k` at `m = k - (n-1)/2` it sums `hi sinc(hi m) - lo sinc(lo m)` over the passbands and multiplies by the window. With `scale` on, it divides by the response at one reference frequency: 0 when the first passband starts at DC, Nyquist when it ends there, the band centre otherwise.

**Data structures.** One `n`-double window buffer and one `n`-double kernel. The pass-band edge array holds at most two bands (`double bands[4]`). The result is a packed machine-real list (`sig_emit_vec`).

**Complexity / limits.** `O(n * bands)` for the taps plus the cost of the `WindowSequence` evaluation (`O(n)` for the closed-form windows, more for `"DPSS"`). Machine precision only. A malformed band specification gives `::spec`, and a window specification that `WindowSequence` rejects leaves the call unevaluated. It has no data surface, so no packed or `Compile[]` path.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), §7.5 (FIR design by windowing).
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/firdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/firdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_firdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_firdesign.c)

## Notes & additional examples

### Notes

- This is scipy's `firwin(n, cutoff/Pi, window=w)` (MATLAB `fir1`) with frequencies in radians per sample: the ideal response `Sin[wc t]/(Pi t)` (or band combinations) at `t = k - (n-1)/2`, times the symmetric window, then scaled to unit gain at DC (lowpass, bandstop), at Nyquist (highpass), or at the band centre (bandpass).
- The window `w` is any `WindowSequence` specification, sampled symmetrically: `"Hamming"` by default (scipy's 0.54/0.46, not the 25/46 `HammingWindow` that `LowpassFilter` uses, so the two kernels differ in the fourth decimal), `"Blackman"`, `{"Kaiser", beta}`, `"Rectangular"`, and so on.
- Highpass and bandstop designs need an odd `n`, since an even linear-phase kernel has a zero at `Pi` (else `::odd`). A malformed band spec gives `::spec`.
- The result is a machine-real list of length `n`. Apply it with `ListConvolve`, or compare it with the band filters' own kernels (filter `UnitVector[n, (n + 1)/2]` with `Padding -> 0`).
