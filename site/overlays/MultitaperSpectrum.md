### Worked examples

```mathematica
In[1]:= MultitaperSpectrum[N[Range[8]], 2]  (* {f, P}: Thomson's estimate with 2 nw - 1 = 3 Slepian tapers *)
```

```mathematica
In[1]:= x = N[Table[Sin[2 Pi 0.2 k] + 0.1 Sin[k^2/7], {k, 0, 255}]];  (* a tone at 0.2 cycles per sample plus a weak chirp *)
```

```mathematica
In[1]:= {f, p} = MultitaperSpectrum[x, 4]; f[[Ordering[p, -1]]]  (* the peak sits at the tone, to the 1/256 resolution of the frequency grid *)
```

```mathematica
In[1]:= Round[Take[p, {50, 54}], 0.01]  (* the default adaptive weights give a flat-topped peak about 2 nw bins wide *)
```

```mathematica
In[1]:= Round[Take[Last[MultitaperSpectrum[x, 4, Method -> "Eigenvalue"]], {50, 54}], 0.01]  (* eigenvalue-weighted averaging of the tapered periodograms *)
```

```mathematica
In[1]:= Round[Take[Last[MultitaperSpectrum[x, 4, Method -> "Unity"]], {50, 54}], 0.01]  (* a plain average of the tapered periodograms *)
```

```mathematica
In[1]:= Round[Take[Last[MultitaperSpectrum[x, 2.5, Tapers -> 3, Method -> "Unity"]], {50, 54}], 0.01]  (* a smaller time-halfbandwidth product and an explicit taper count narrow the peak *)
```

```mathematica
In[1]:= Dimensions[MultitaperSpectrum[x, 4, SamplingFrequency -> 100, FFTLength -> 512]]  (* zero-padding to 512 points refines the grid; the axis is in hertz *)
```

```mathematica
In[1]:= Head[MultitaperSpectrum[NDArray[x], 4]]  (* an NDArray signal gives an NDArray {f, P} *)
```

### Notes

- This is MATLAB `pmtm`: the tapered periodograms `Abs[Fourier[E_k x]]^2` over the Slepian tapers `E_k` of `SlepianSequences[n, nw, K]`, combined by `Method -> "Adaptive"` (default; Thomson's iterative weights, as `pmtm`), `"Eigenvalue"` (weighted by the concentration ratios) or `"Unity"` (plain mean).
- Options: `Tapers` (default `Floor[2 nw] - 1`; the adaptive method needs at least 2), `SamplingFrequency` (1), `FFTLength` (default the signal length; at least it). Requires `0 < nw < Length[x]/2`, otherwise `MultitaperSpectrum::args`.
- Real data gives the one-sided density (doubled except at 0 and Nyquist) over `0 .. fs/2`; complex data a two-sided density in fftfreq order. The density is per hertz, so integrating it over frequency approximates the mean square of `x`.
- Machine precision; plain, packed and `NDArray` inputs agree, and the head compiles in `Compile[]`. See also `WelchSpectrum`, `SlepianSequences`.
