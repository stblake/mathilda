### Worked examples

```mathematica
In[1]:= FourierResample[{0., 1., 0., -1.}, 8]  (* a band-limited periodic signal is interpolated exactly *)
```

```mathematica
In[1]:= FourierResample[N[Cos[2 Pi Range[0, 7]/8]], 4]  (* downsampling truncates the spectrum *)
```

```mathematica
In[1]:= FourierResample[{1., 2., 3., 4.}, 2]  (* the Nyquist bin of the shorter length is folded, as scipy does *)
```

```mathematica
In[1]:= Round[FourierResample[{1., 2., 3., 4., 5.}, 10], 0.0001]  (* the signal is treated as periodic: a ramp rings at the wrap-around *)
```

```mathematica
In[1]:= Chop[FourierResample[{1., I, -1., -I}, 8]]  (* complex data is resampled with complex transforms *)
```

```mathematica
In[1]:= Round[FourierResample[{{1., 0.}, {0., 1.}, {-1., 0.}, {0., -1.}}, 8], 0.0001]  (* a matrix is time x channels *)
```

```mathematica
In[1]:= FourierResample[NDArray[{0., 1., 0., -1.}], 8]  (* an NDArray in gives an NDArray out *)
```

```mathematica
In[1]:= cfr = Compile[{{v, _Real, 1}}, FourierResample[v, 8]]; cfr[{0., 1., 0., -1.}]  (* the head lowers inside Compile *)
```

### Notes

- This is `scipy.signal.resample(x, n)` and MATLAB's `interpft`: the DFT of `x` is
  zero-padded (upsampling) or truncated (downsampling) to `n` bins and inverted, scaled by
  `n/Length[x]`. The signal is assumed **periodic**, so a discontinuity between the last and
  first sample rings (Gibbs).
- When the shorter of the two lengths is even, its Nyquist bin is split in half (upsampling)
  or folded (downsampling) exactly as scipy does, so the values agree with scipy's.
- A real signal uses real-to-complex transforms; a complex signal uses complex transforms and
  gives a complex result. A matrix is time x channels. Machine precision.
- Surfaces: plain, packed and `NDArray` input; compiles as `FourierResample[v, n]`.
- See also: `RationalResample` (no periodicity assumption), `ArrayResample`, `Fourier`.
