### Worked examples

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[2], 1.3]  (* the D4 scaling function at a machine point *)
```

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[2], 13/10, WorkingPrecision -> 30]  (* the same point at 30 digits *)
```

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[2], {0, 1, 2, 3}]  (* the values at the integers, (1 + Sqrt[3])/2 and (1 - Sqrt[3])/2 *)
```

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[2], 1.3, MaxRecursion -> 4]  (* a coarser dyadic grid changes the interpolated value *)
```

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[2], 5.]  (* zero outside the support [0, 2n - 1] *)
```

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[2], x] /. x -> 1.3  (* a symbolic argument gives a Piecewise interpolant with the same values *)
```

```mathematica
In[1]:= NIntegrate[WaveletPhi[DaubechiesWavelet[4], x], {x, 0, 7}]  (* normalised to unit integral *)
```

```mathematica
In[1]:= WaveletPhi[HaarWavelet[], {-0.5, 0, 0.5, 1}]  (* the Haar scaling function is 1 on [0, 1) *)
```

### Notes

- Daubechies values are the cascade's exact values on the dyadic grid of spacing `2^-MaxRecursion` (default 8), linearly interpolated between grid points.
- The result precision is the smaller of `WorkingPrecision` and the precision of `x`. An exact `x` therefore gives a machine Real by default.
- A symbolic `x` returns `Piecewise[{{InterpolatingFunction[...][x], 0 <= x <= 2n - 1}}, 0]`, which can be used in `NIntegrate`, `Plot` or as `NDSolve` initial data. A `List` `x` is mapped element by element.
- Attributes: `Protected`. A wavelet object is not a number, so there is no packed-array or `Compile[]` surface.
