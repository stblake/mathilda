### Worked examples

```mathematica
In[1]:= WaveletFilterCoefficients[DaubechiesWavelet[2], "PrimalLowpass"]  (* the four D4 taps, normalised to sum 1 *)
```

```mathematica
In[1]:= WaveletFilterCoefficients[DaubechiesWavelet[2], "PrimalHighpass"]  (* the quadrature-mirror highpass, indexed 2 - 2n .. 1 *)
```

```mathematica
In[1]:= WaveletFilterCoefficients[HaarWavelet[]]  (* lowpass is the default *)
```

```mathematica
In[1]:= WaveletFilterCoefficients[DaubechiesWavelet[3], "PrimalLowpass", WorkingPrecision -> 25]  (* six taps at 25 digits *)
```

```mathematica
In[1]:= Total[WaveletFilterCoefficients[DaubechiesWavelet[3], "PrimalLowpass"][[All, 2]]^2]  (* the sum of squares is 1/2 in this normalisation *)
```

```mathematica
In[1]:= h = WaveletFilterCoefficients[DaubechiesWavelet[3]][[All, 2]]; Chop[h[[1 ;; 4]] . h[[3 ;; 6]]]  (* orthogonal to its even shifts *)
```

### Notes

- The lowpass filter `h` is normalised to `Sum h_k = 1` (so `Sum h_k^2 = 1/2`). The rows are `{k, h_k}` for `k = 0 .. 2n-1`.
- The highpass filter is `g_k = (-1)^k h_(1-k)` for `k = 2 - 2n .. 1`. The `"Dual..."` names give the same filters, since the family is orthogonal.
- The Daubechies filter comes from spectral factorisation of the Daubechies polynomial, keeping the roots inside the unit circle (the minimum-phase factor), at any `WorkingPrecision`.
- Attributes: `Protected`.
