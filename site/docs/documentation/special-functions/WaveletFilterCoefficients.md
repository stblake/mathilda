# WaveletFilterCoefficients

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WaveletFilterCoefficients[wave, "PrimalLowpass" | "PrimalHighpass"]`**

the filter {{k, h\_k}, ...} of HaarWavelet\[\] or DaubechiesWavelet\[n\] (Sum h\_k = 1), by spectral factorisation of the Daubechies polynomial. WorkingPrecision -\> p.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The four D4 taps, normalised to sum 1

```mathematica
In[1]:= WaveletFilterCoefficients[DaubechiesWavelet[2], "PrimalLowpass"]
Out[1]= {{0, 0.341506}, {1, 0.591506}, {2, 0.158494}, {3, -0.0915064}}
```

The quadrature-mirror highpass, indexed 2 - 2n .. 1

```mathematica
In[2]:= WaveletFilterCoefficients[DaubechiesWavelet[2], "PrimalHighpass"]
Out[2]= {{-2, -0.0915064}, {-1, -0.158494}, {0, 0.591506}, {1, -0.341506}}
```

Lowpass is the default

```mathematica
In[3]:= WaveletFilterCoefficients[HaarWavelet[]]
Out[3]= {{0, 0.5}, {1, 0.5}}
```

Six taps at 25 digits

```mathematica
In[4]:= WaveletFilterCoefficients[DaubechiesWavelet[3], "PrimalLowpass", WorkingPrecision -> 25]
Out[4]= {{0, 0.2352336038920818403766646}, {1, 0.5705584579157218128800628}, {2, 0.3251825002631162642534674}, {3, -0.09546720778416368075332911}, {4, -0.06041610415519810463013197}, {5, 0.02490874986844186787326629}}
```

The sum of squares is 1/2 in this normalisation

```mathematica
In[5]:= Total[WaveletFilterCoefficients[DaubechiesWavelet[3], "PrimalLowpass"][[All, 2]]^2]
Out[5]= 0.5
```

Orthogonal to its even shifts

```mathematica
In[6]:= h = WaveletFilterCoefficients[DaubechiesWavelet[3]][[All, 2]]; Chop[h[[1 ;; 4]] . h[[3 ;; 6]]]
Out[6]= 0
```

## Implementation notes

**Algorithm.** `builtin_waveletfiltercoefficients` reads the family with `wv_family`, an optional filter name (`"PrimalLowpass"`/`"DualLowpass"` for lowpass, `"PrimalHighpass"`/`"DualHighpass"` for highpass; lowpass when none is given) and `WorkingPrecision`. The Daubechies filter (`wv_daubechies_filter`) is a spectral factorisation: the roots of `P(y) = Sum_(k<n) Binomial[n-1+k, k] y^k` are found by Durand-Kerner in MPFR complex arithmetic, mapped through `z + 1/z = 2 - 4y`, and the root with `|z| < 1` is kept. `h` is the reversed coefficient list of `(1 + z)^n Prod (z - z_j)`, normalised to `Sum h = 1`. Haar is `h = {1/2, 1/2}`. Lowpass rows are `{k, h_k}` for `k = 0 .. 2n-1`. Highpass rows are `{k, (-1)^k h_(1-k)}` for `k = 2 - 2n .. 1`.

**Data structures.** A temporary `mpfr_t` array of `2n` taps at the working precision plus 32 guard bits (the root finder itself runs at `p + 64 + 4n` bits). The result is a `List` of `{Integer, Real}` pairs, machine Reals by default or MPFR numbers at the requested precision.

**Complexity / limits.** Durand-Kerner on the degree-`n - 1` polynomial costs `O(n^2)` per iteration, and the product expansion `O(n^2)`. `n` is limited to 512. An unknown filter name or option leaves the call unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [HaarWavelet](../../special-functions/HaarWavelet/), [DaubechiesWavelet](../../special-functions/DaubechiesWavelet/), [WaveletPhi](../../special-functions/WaveletPhi/), [WaveletPsi](../../special-functions/WaveletPsi/), [Piecewise](../../control-flow/Piecewise/), [Interpolation](../../functional-programming/Interpolation/), [NDSolve](../../numerical-calculus/NDSolve/), [NIntegrate](../../numerical-calculus/NIntegrate/)

- I. Daubechies, *Ten Lectures on Wavelets* (SIAM, 1992), ch. 6.
- Source: [`src/wavelets.c`](https://github.com/stblake/mathilda/blob/main/src/wavelets.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_wavelets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_wavelets.c)

## Notes & additional examples

### Notes

- The lowpass filter `h` is normalised to `Sum h_k = 1` (so `Sum h_k^2 = 1/2`). The rows are `{k, h_k}` for `k = 0 .. 2n-1`.
- The highpass filter is `g_k = (-1)^k h_(1-k)` for `k = 2 - 2n .. 1`. The `"Dual..."` names give the same filters, since the family is orthogonal.
- The Daubechies filter comes from spectral factorisation of the Daubechies polynomial, keeping the roots inside the unit circle (the minimum-phase factor), at any `WorkingPrecision`.
- Attributes: `Protected`.
