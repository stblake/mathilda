### Worked examples

```mathematica
In[1]:= Chop[LeastSquaresFilterKernel[{"Lowpass", Pi/2}, 7]]  (* the truncated ideal half-band response: Sin[wc t]/(Pi t) at t = -3, ..., 3 *)
```

```mathematica
In[1]:= Chop[LeastSquaresFilterKernel[{"Highpass", Pi/2}, 7]]  (* the complementary highpass: an impulse minus the lowpass for odd n *)
```

```mathematica
In[1]:= {LeastSquaresFilterKernel[{"Bandpass", {1.0, 2.0}}, 5], LeastSquaresFilterKernel[{"Bandstop", {1.0, 2.0}}, 5]}  (* band types take a pair of edges *)
```

```mathematica
In[1]:= h = LeastSquaresFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}}, 11];  (* a multiband design: passband to 1.0, stopband from 1.5, the gap a free transition *)
```

```mathematica
In[1]:= Round[h, 0.0001]  (* the symmetric (linear-phase) 11-tap kernel *)
```

```mathematica
In[1]:= Round[Abs[Total[h Exp[-I # Range[0, 10]]]] & /@ {0.5, 2.5}, 0.001]  (* its magnitude response in the passband and in the stopband *)
```

```mathematica
In[1]:= Round[LeastSquaresFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}, {1, 10}}, 11], 0.0001]  (* a third list weights the bands; here stopband error costs ten times more *)
```

```mathematica
In[1]:= Round[LeastSquaresFilterKernel[{{{0, Pi}}, {{0, 1}}}, 9], 0.0001]  (* a gain pair {start, end} asks for a linear ramp across the band *)
```

```mathematica
In[1]:= LeastSquaresFilterKernel[{"Lowpass", 0.5}, 4]  (* the single-band forms accept an even length *)
```

### Notes

- Frequencies are in radians per sample, with Nyquist at `Pi`; band edges must be ascending within `[0, Pi]`.
- The single-band forms `{"Lowpass" | "Highpass", wc}` and `{"Bandpass" | "Bandstop", {w1, w2}}` give the truncated ideal impulse response, which is the least-squares optimum over the whole band with no transition region. The result is not windowed (see `WindowedFilterKernel`) and not rescaled.
- The multiband form `{{{a1, b1}, ...}, {g1, ...}(, {wt1, ...})}` is scipy's `firls` (MATLAB `firls`) with bands divided by `Pi`: it minimises the weighted integral squared error over the listed bands only. It needs an odd `n` (else `::odd`); a gain may be a number or a `{start, end}` pair for a linear segment; weights must be positive.
- The result is a plain machine-real list of length `n`, symmetric about its centre. Apply it with `ListConvolve`. A malformed specification gives `::spec` and stays unevaluated.
