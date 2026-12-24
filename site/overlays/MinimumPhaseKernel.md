### Worked examples

```mathematica
In[1]:= h = EquirippleFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}}, 15];  (* a 15-tap linear-phase lowpass *)
```

```mathematica
In[1]:= hm = MinimumPhaseKernel[h];  (* the homomorphic (cepstral) conversion *)
```

```mathematica
In[1]:= {Length[hm], Round[hm, 0.0001]}  (* half the length (rounded up), with the energy at the front *)
```

```mathematica
In[1]:= Max[Abs[x /. NSolve[Reverse[hm] . x^Range[0, 7] == 0, x]]]  (* every zero lies inside the unit circle: the kernel is minimum phase *)
```

```mathematica
In[1]:= mag[k_, w_] := Abs[Total[k Exp[-I w Range[0, Length[k] - 1]]]];  (* a small helper for the magnitude response *)
```

```mathematica
In[1]:= Round[{mag[hm, 0.5]^2, mag[h, 0.5], mag[hm, 2.5]^2, mag[h, 2.5]}, 0.001]  (* the squared magnitude tracks the original magnitude: near 1 in the passband, near 0 in the stopband *)
```

```mathematica
In[1]:= Round[MinimumPhaseKernel[h, Method -> "Hilbert"], 0.001]  (* the Hilbert-transform method gives a close but different kernel *)
```

```mathematica
In[1]:= MinimumPhaseKernel[{0.25, 0.5, 0.25}]  (* the shortest case: a 3-tap kernel gives 2 taps *)
```

```mathematica
In[1]:= Round[MinimumPhaseKernel[WindowedFilterKernel[{"Lowpass", 1.0}, 11]], 0.0001]  (* any linear-phase kernel can be converted *)
```

### Notes

- This is scipy's `minimum_phase(h, method)` with its default FFT length `2^Ceiling[Log2[2 (n - 1)/0.01]]`. The output has `Ceiling[n/2]` taps, and its magnitude response approximates the square root of `h`'s, so convolving it with its own reverse approximately reproduces `h`'s magnitude.
- `Method -> "Homomorphic"` (the default) folds the real cepstrum of `Log[Abs[H]]` onto causal time and agrees with scipy to rounding. `Method -> "Hilbert"` is the Hilbert-transform method of Oppenheim & Schafer. It is ill-conditioned, so Mathilda symmetrises the zero-phase response first, which makes its answer deterministic; it agrees with scipy to about `1e-4`.
- `h` should be a real linear-phase (symmetric) kernel with at least 3 taps. Shorter or non-numeric input leaves the call unevaluated.
- Packed and `NDArray` input are read from the buffer; the answer is a list. The call compiles (`Compile[{{v, _Real, 1}}, MinimumPhaseKernel[v]]`). Machine precision only.
