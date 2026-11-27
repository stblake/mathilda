### Worked examples

```mathematica
In[1]:= DaubechiesWavelet[]  (* the default is two vanishing moments *)
```

```mathematica
In[1]:= WaveletFilterCoefficients[DaubechiesWavelet[3], "PrimalLowpass"]  (* n vanishing moments give 2n taps *)
```

```mathematica
In[1]:= Length[WaveletFilterCoefficients[DaubechiesWavelet[5]]]  (* ten taps for n = 5 *)
```

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[2], {0, 1, 2, 3}]  (* the scaling function at the integers *)
```

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[3], 1.5]  (* a value of the D6 scaling function *)
```

```mathematica
In[1]:= NIntegrate[WaveletPhi[DaubechiesWavelet[4], x], {x, 0, 7}]  (* the scaling function has unit integral *)
```

### Notes

- `DaubechiesWavelet[n]` is an inert object for the orthogonal Daubechies wavelet with `n` vanishing moments (`2n` filter taps, `phi` supported on `[0, 2n - 1]`). `DaubechiesWavelet[]` evaluates to `DaubechiesWavelet[2]`.
- It is consumed by `WaveletPhi`, `WaveletPsi` and `WaveletFilterCoefficients`, which accept an integer `n` from 1 to 512. `DaubechiesWavelet[1]` has the Haar filter, but its `WaveletPhi`/`WaveletPsi` values come from the interpolated cascade rather than the exact step functions of `HaarWavelet[]`.
- Attributes: `Protected`.
