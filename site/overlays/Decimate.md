### Worked examples

```mathematica
In[1]:= x = N[Sin[2 Pi Range[0, 39]/20]];  (* two periods of a sine, 20 samples per period *)
```

```mathematica
In[1]:= Round[Decimate[x, 4], 0.0001]  (* zero-phase anti-alias filtering, then every 4th sample *)
```

```mathematica
In[1]:= Round[Downsample[x, 4], 0.0001]  (* plain Downsample keeps the raw samples, for comparison *)
```

```mathematica
In[1]:= Round[Decimate[x, 4, Method -> "FIR"], 0.0001]  (* a Hamming-window FIR of order 20 q through the polyphase resampler *)
```

```mathematica
In[1]:= Round[Decimate[x, 4, 4], 0.0001]  (* a third argument sets the filter order *)
```

```mathematica
In[1]:= hf = N[Cos[2 Pi 0.4 Range[0, 199]]];  (* a tone at 0.4 cycles per sample, above the new Nyquist rate of 0.125 *)
```

```mathematica
In[1]:= {Max[Abs[Decimate[hf, 4][[10 ;; 40]]]], Max[Abs[Downsample[hf, 4]]]}  (* the filter removes the tone; plain downsampling aliases it at full amplitude *)
```

```mathematica
In[1]:= Length[Decimate[Range[100.], 3]]  (* the result has Ceiling[n/q] samples, starting with the first *)
```

```mathematica
In[1]:= cdm = Compile[{{v, _Real, 1}}, Decimate[v, 4]]; Round[cdm[x], 0.0001] == Round[Decimate[x, 4], 0.0001]  (* the head lowers inside Compile with the same answer *)
```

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
