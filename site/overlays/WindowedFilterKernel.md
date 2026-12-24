### Worked examples

```mathematica
In[1]:= Round[WindowedFilterKernel[{"Lowpass", 1.0}, 9], 0.0001]  (* a 9-tap Hamming-windowed sinc lowpass *)
```

```mathematica
In[1]:= Total[WindowedFilterKernel[{"Lowpass", 1.0}, 9]]  (* a lowpass kernel is scaled to unit gain at DC *)
```

```mathematica
In[1]:= Total[WindowedFilterKernel[{"Highpass", 2.0}, 9] (-1)^Range[0, 8]]  (* a highpass kernel is scaled to unit gain at Nyquist *)
```

```mathematica
In[1]:= h = WindowedFilterKernel[{"Bandpass", {1.0, 2.0}}, 31];  (* a 31-tap bandpass *)
```

```mathematica
In[1]:= Round[Abs[Total[h Exp[-I # Range[0, 30]]]] & /@ {0.2, 1.5, 2.8}, 0.0001]  (* unit gain at the band centre, small gain outside *)
```

```mathematica
In[1]:= Round[WindowedFilterKernel[{"Bandstop", {1.0, 2.0}}, 9], 0.0001]  (* a bandstop kernel, scaled to unit DC gain *)
```

```mathematica
In[1]:= Round[WindowedFilterKernel[{"Lowpass", 1.0}, 9, "Blackman"], 0.0001]  (* any WindowSequence specification as the window *)
```

```mathematica
In[1]:= Round[WindowedFilterKernel[{"Lowpass", 1.0}, 9, {"Kaiser", 8.6}], 0.0001]  (* a parametrised window: Kaiser with beta = 8.6 *)
```

```mathematica
In[1]:= Round[WindowedFilterKernel[{"Lowpass", 1.0}, 8], 0.0001]  (* an even length is allowed for lowpass and bandpass *)
```

### Notes

- This is scipy's `firwin(n, cutoff/Pi, window=w)` (MATLAB `fir1`) with frequencies in radians per sample: the ideal response `Sin[wc t]/(Pi t)` (or band combinations) at `t = k - (n-1)/2`, times the symmetric window, then scaled to unit gain at DC (lowpass, bandstop), at Nyquist (highpass), or at the band centre (bandpass).
- The window `w` is any `WindowSequence` specification, sampled symmetrically: `"Hamming"` by default (scipy's 0.54/0.46, not the 25/46 `HammingWindow` that `LowpassFilter` uses, so the two kernels differ in the fourth decimal), `"Blackman"`, `{"Kaiser", beta}`, `"Rectangular"`, and so on.
- Highpass and bandstop designs need an odd `n`, since an even linear-phase kernel has a zero at `Pi` (else `::odd`). A malformed band spec gives `::spec`.
- The result is a machine-real list of length `n`. Apply it with `ListConvolve`, or compare it with the band filters' own kernels (filter `UnitVector[n, (n + 1)/2]` with `Padding -> 0`).
