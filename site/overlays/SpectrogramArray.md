### Worked examples

```mathematica
In[1]:= SpectrogramArray[{1, 2, 3, 4}, 2, 2]  (* the transforms of the partitions {1, 2} and {3, 4}, one row each; always complex *)
```

```mathematica
In[1]:= SpectrogramArray[{1, 2, 3, 4, 5}, 2, 2]  (* there are Ceiling[5/2] rows; the last partition is padded with the final sample *)
```

```mathematica
In[1]:= x = N[Table[If[k < 64, Sin[2 Pi k/8], Sin[2 Pi k/4]], {k, 0, 127}]];  (* a tone that jumps from 1/8 to 1/4 cycles per sample halfway through *)
```

```mathematica
In[1]:= Ordering[Abs[#], -1][[1]] & /@ SpectrogramArray[x, 32, 32][[All, 1 ;; 16]]  (* the strongest bin of each 32-sample frame moves from 5 to 9: (k - 1)/32 cycles per sample *)
```

```mathematica
In[1]:= y = N[Table[Sin[2 Pi k^2/2048], {k, 0, 255}]];  (* a linear chirp whose frequency rises from 0 to 1/4 *)
```

```mathematica
In[1]:= Ordering[Abs[#], -1][[1]] & /@ SpectrogramArray[y, 32, 32][[All, 1 ;; 17]]  (* the spectrogram tracks the chirp frame by frame *)
```

```mathematica
In[1]:= Dimensions[SpectrogramArray[x]]  (* the defaults: n = 2^Round[Log2[128]/2 + 1] = 16 and offset Round[16/3] = 5, so 26 rows *)
```

```mathematica
In[1]:= Round[Abs[SpectrogramArray[x, 16, 64, HannWindow]][[All, 1 ;; 9]], 0.01]  (* a window function tapers each partition and spreads a tone over neighbouring bins *)
```

```mathematica
In[1]:= SpectrogramArray[{1, 2, 3, 4}, 2, 2, FourierParameters -> {0, 1}]  (* the unitary convention instead of the default {1, -1} *)
```

```mathematica
In[1]:= Head[SpectrogramArray[NDArray[x], 32, 16]]  (* an NDArray signal gives an NDArray matrix *)
```

### Notes

- Row `r` is `Fourier[w Take[x, {(r - 1) d + 1, (r - 1) d + n}], FourierParameters -> {1, -1}]`, indices past the end reading the final sample. Rows are time and columns frequency: column `k` is `(k - 1)/n` cycles per sample, the upper half mirroring the lower half for real data.
- Defaults: `n = 2^Round[Log2[Length[x]]/2 + 1]` (round half to even), `d = Round[n/3]`, no window. A window is a list of `n` weights or a window function sampled at `-1/2 + k/(n - 1)`.
- The result is a complex matrix even when the imaginary parts vanish; take `Abs[...]^2` for a power spectrogram. `ShortTimeFourier` wraps the same matrix in an object that `InverseShortTimeFourier` can invert.
- Unlike `scipy.signal.spectrogram` / `stft` there is no detrending, scaling by the window or one-sided folding, and the end is padded by repetition rather than zeros.
- Machine precision; plain, packed and `NDArray` inputs agree bit for bit, and the head compiles in `Compile[]` (a rank-2 complex result).
- See also: `ShortTimeFourier`, `PeriodogramArray`, `WelchSpectrum`, `Fourier`.
