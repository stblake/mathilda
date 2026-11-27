### Worked examples

```mathematica
In[1]:= HaarWavelet[]  (* an inert wavelet object *)
```

```mathematica
In[1]:= WaveletPhi[HaarWavelet[], x]  (* the scaling function as an exact Piecewise *)
```

```mathematica
In[1]:= WaveletPsi[HaarWavelet[], x]  (* the wavelet as an exact Piecewise *)
```

```mathematica
In[1]:= WaveletPhi[HaarWavelet[], {-0.5, 0, 0.5, 1}]  (* 1 on [0, 1), returned as Reals *)
```

```mathematica
In[1]:= WaveletPhi[HaarWavelet[], 1/2]  (* an exact point still gives a Real *)
```

```mathematica
In[1]:= WaveletFilterCoefficients[HaarWavelet[], "PrimalHighpass"]  (* the two-tap highpass filter *)
```

### Notes

- `HaarWavelet[]` represents the Haar wavelet. It has no evaluation rule of its own and is interpreted by `WaveletPhi`, `WaveletPsi` and `WaveletFilterCoefficients`.
- `phi = 1` on `[0, 1)`; `psi = 1` on `(0, 1/2)` and `-1` on `(1/2, 1)`, with `psi(0) = psi(1/2) = 0`. The lowpass filter is `{1/2, 1/2}`.
- Attributes: `Protected`.
