### Worked examples

```mathematica
In[1]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2., 3., 4., 5., 6.}, 2, 2]]  (* frames that tile the signal without overlap reconstruct it exactly *)
```

```mathematica
In[1]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2., 3., 4.}, 2, 1]]  (* overlapping frames are summed: (rows - 1) d + n samples, no normalisation *)
```

```mathematica
In[1]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2., 3., 4.}, 4, 4, HannWindow]]  (* a windowed transform comes back multiplied by the window *)
```

```mathematica
In[1]:= x = N[Table[If[k < 64, Sin[2 Pi k/8], Sin[2 Pi k/4]], {k, 0, 127}]];  (* a two-tone test signal *)
```

```mathematica
In[1]:= Max[Abs[Take[InverseShortTimeFourier[ShortTimeFourier[x, 32, 32]], 128] - x]] < 10^-14  (* the round trip is exact to rounding *)
```

```mathematica
In[1]:= Length[InverseShortTimeFourier[ShortTimeFourier[x, 32, 16]]]  (* 8 frames of 32 every 16 give 7 16 + 32 = 144 samples *)
```

```mathematica
In[1]:= InverseShortTimeFourier[ShortTimeFourier[{1., 2. I, 3., 4.}, 2, 2]]  (* a complex signal comes back complex *)
```

### Notes

- The overlap-add of the inverse transforms of the rows of `stfd["Data"]` (each the inverse of the `FourierParameters -> {1, -1}` transform), placed every `"PartitionOffset"` samples: `(rows - 1) d + n` samples in all, including any padding of the last frames.
- There is **no** window normalisation. `scipy.signal.istft` divides by the summed squared window, which reconstructs a constant-overlap-add (COLA) windowed transform; here an overlap or a window shows up in the result. To recover the signal, use `d = n` with no window, or divide by the overlap-added window yourself.
- A result whose imaginary parts are all below `1000 $MachineEpsilon` of its largest real part is returned real.
- It takes a `ShortTimeFourierData` object, so it is exempt from `Compile[]`; an argument that is not such an object stays unevaluated.
- See also: `ShortTimeFourier`, `SpectrogramArray`, `InverseFourier`.
