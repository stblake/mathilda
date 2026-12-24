### Worked examples

```mathematica
In[1]:= h = EquirippleFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}}, 15];  (* a 15-tap lowpass: passband [0, 1], stopband [1.5, Pi] *)
```

```mathematica
In[1]:= Round[h, 0.0001]  (* the symmetric, linear-phase kernel *)
```

```mathematica
In[1]:= resp = Abs[Table[Total[h Exp[-I w Range[0, 14]]], {w, 0., Pi, Pi/64}]];  (* the magnitude response on a 65-point grid *)
```

```mathematica
In[1]:= Round[{Max[Abs[Take[resp, 21] - 1]], Max[Take[resp, -33]]}, 0.0001]  (* the peak passband and stopband errors are equal: the error is equiripple *)
```

```mathematica
In[1]:= Round[EquirippleFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}, {1, 10}}, 15], 0.0001]  (* a weight of 10 on the stopband trades a larger passband ripple for a ten times smaller stopband one *)
```

```mathematica
In[1]:= Round[EquirippleFilterKernel[{{{0, 0.8}, {1.2, 2.0}, {2.4, Pi}}, {0, 1, 0}}, 21], 0.0001]  (* a bandpass from three bands *)
```

```mathematica
In[1]:= Round[EquirippleFilterKernel[{{{0, 1.0}, {1.5, Pi}}, {1, 0}}, 14], 0.0001]  (* an even length gives a type II kernel (zero response at Pi) *)
```

```mathematica
In[1]:= Round[ListConvolve[h, N[Table[Sin[0.3 k] + Sin[2.5 k], {k, 0, 29}]]] - Table[Sin[0.3 k], {k, 7, 22}], 0.01]  (* applied with ListConvolve it removes the fast tone; residuals are the passband ripple *)
```

### Notes

- Bands are `{{a1, b1}, ...}` in radians per sample, ascending within `[0, Pi]`, with one constant gain per band and optional positive weights `{wt1, ...}`; the gaps between bands are unconstrained transitions.
- The algorithm is the Parks–McClellan Remez exchange, a port of the Janovetz C code behind scipy's `remez` (grid density 16, at most 25 iterations). It agrees with `scipy.signal.remez(n, bands/(2 Pi), gains)` to rounding; MATLAB's equivalent is `firpm`.
- Lengths from 3 to 100000. An odd length gives a type I kernel and an even length a type II kernel, which forces zero response at `Pi`, so do not ask for a highpass with an even length.
- A non-converging exchange gives `::conv`. A single-band spec such as `{"Lowpass", wc}` or a sloped gain gives `::spec`. Either way the call stays unevaluated.
- The result is a machine-real list of length `n`. Pair it with `MinimumPhaseKernel` to get a shorter minimum-phase kernel with the square-root magnitude.
