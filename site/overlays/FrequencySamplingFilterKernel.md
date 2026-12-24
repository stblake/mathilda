### Worked examples

```mathematica
In[1]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.5, Pi}, {1, 1, 0, 0}}, 11], 0.0001]  (* a lowpass: gain 1 up to 1.0, falling linearly to 0 at 1.5 *)
```

```mathematica
In[1]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.5, Pi}, {1, 1, 0, 0}}, 11, None], 0.0001]  (* with None as the third argument there is no window *)
```

```mathematica
In[1]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.5, Pi}, {1, 1, 0, 0}}, 11, {"Kaiser", 5}], 0.0001]  (* any WindowSequence specification as the window *)
```

```mathematica
In[1]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.0, Pi}, {1, 1, 0, 0}}, 11], 0.0001]  (* a repeated frequency makes a step in the gain *)
```

```mathematica
In[1]:= h = FrequencySamplingFilterKernel[{{0, 0.5, 1.0, 2.0, 2.5, Pi}, {0, 0, 1, 1, 0, 0}}, 41];  (* a 41-tap bandpass with linear transition bands *)
```

```mathematica
In[1]:= Round[Abs[Total[h Exp[-I # Range[0, 40]]]] & /@ {0.25, 1.5, 2.9}, 0.001]  (* the response follows the prescribed gains *)
```

```mathematica
In[1]:= Round[FrequencySamplingFilterKernel[{{0, Pi}, {0, 1}}, 9], 0.0001]  (* a gain rising linearly with frequency *)
```

```mathematica
In[1]:= Round[FrequencySamplingFilterKernel[{{0, 1.0, 1.5, Pi}, {1, 1, 0, 0}}, 10], 0.0001]  (* an even length needs zero gain at Pi *)
```

### Notes

- This is scipy's `firwin2(n, f/Pi, g, window=w)` (MATLAB `fir2`): frequencies in radians per sample with `0 = f1 <= ... <= fk = Pi`, gains linearly interpolated between them, and a frequency may be repeated once to make a step. Neither 0 nor `Pi` may be repeated.
- Algorithm: the interpolated gain is sampled on `2^Ceiling[Log2[n]] + 1` points from 0 to `Pi`, given the linear phase of an `n`-tap kernel, transformed back with an inverse real FFT, truncated to `n` taps and multiplied by the window. The default window is `"Hamming"` (0.54/0.46); `None` gives no window.
- An even `n` needs gain 0 at `Pi` (else `::nyq`); a malformed specification gives `::spec`.
- The result is a symmetric machine-real list of length `n`.
