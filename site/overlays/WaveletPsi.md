### Worked examples

```mathematica
In[1]:= WaveletPsi[DaubechiesWavelet[2], 0.4]  (* the D4 wavelet at a machine point *)
```

```mathematica
In[1]:= WaveletPsi[DaubechiesWavelet[2], {-1, 0, 1, 2}]  (* values at the integers of the support [1 - n, n] *)
```

```mathematica
In[1]:= WaveletPsi[DaubechiesWavelet[3], 1/2, WorkingPrecision -> 20]  (* an exact point at 20 digits *)
```

```mathematica
In[1]:= WaveletPsi[DaubechiesWavelet[2], 0.4, MaxRecursion -> 12]  (* a finer grid *)
```

```mathematica
In[1]:= Chop[NIntegrate[WaveletPsi[DaubechiesWavelet[2], x], {x, -1, 2}]]  (* zero mean *)
```

```mathematica
In[1]:= WaveletPsi[HaarWavelet[], {0.25, 0.5, 0.75, 1.5}]  (* the Haar wavelet is 0 at its jumps *)
```

```mathematica
In[1]:= WaveletPsi[HaarWavelet[], x]  (* a symbolic Haar argument gives an exact Piecewise *)
```

### Notes

- `WaveletPsi[wave, x]` is `psi(x) = 2 Sum g_k phi(2x - k)` with `g_k = (-1)^k h_(1-k)`, sampled on the same dyadic grid as `WaveletPhi` and linearly interpolated. It is supported on `[1 - n, n]`.
- Haar: `1` on `(0, 1/2)`, `-1` on `(1/2, 1)`, and `0` elsewhere, including `psi(0) = psi(1/2) = 0`.
- An `Indeterminate` argument returns `Indeterminate`.
- Attributes: `Protected`. A wavelet object is not a number, so there is no packed-array or `Compile[]` surface.
