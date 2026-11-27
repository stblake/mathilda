# DaubechiesWavelet

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DaubechiesWavelet[n]`**

represents the Daubechies wavelet with n vanishing moments

<details>
<summary>Notes</summary>

(2n filter taps); DaubechiesWavelet\[\] is DaubechiesWavelet\[2\].

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The default is two vanishing moments

```mathematica
In[1]:= DaubechiesWavelet[]
Out[1]= DaubechiesWavelet[2]
```

N vanishing moments give 2n taps

```mathematica
In[2]:= WaveletFilterCoefficients[DaubechiesWavelet[3], "PrimalLowpass"]
Out[2]= {{0, 0.235234}, {1, 0.570558}, {2, 0.325183}, {3, -0.0954672}, {4, -0.0604161}, {5, 0.0249087}}
```

Ten taps for n = 5

```mathematica
In[3]:= Length[WaveletFilterCoefficients[DaubechiesWavelet[5]]]
Out[3]= 10
```

The scaling function at the integers

```mathematica
In[4]:= WaveletPhi[DaubechiesWavelet[2], {0, 1, 2, 3}]
Out[4]= {0.0, 1.36603, -0.366025, 0.0}
```

A value of the D6 scaling function

```mathematica
In[5]:= WaveletPhi[DaubechiesWavelet[3], 1.5]
Out[5]= 0.441122
```

The scaling function has unit integral

```mathematica
In[6]:= NIntegrate[WaveletPhi[DaubechiesWavelet[4], x], {x, 0, 7}]
Out[6]= 1.0
```

## Implementation notes

**Algorithm.** `builtin_daubechieswavelet` only rewrites `DaubechiesWavelet[]` to `DaubechiesWavelet[2]`; `DaubechiesWavelet[n]` is otherwise an inert object. The consumers `WaveletPhi`, `WaveletPsi` and `WaveletFilterCoefficients` recognise it through `wv_family` (integer `1 <= n <= 512`) and compute the `2n`-tap filter by spectral factorisation (`wv_daubechies_filter`) and the cascade grid (`wv_grid_build`).

**Data structures.** None of its own: the object is an ordinary `Expr`, `DaubechiesWavelet[n]`. The consumers memoise the last cascade grid.

**Complexity / limits.** Constant time. An `n` outside `1 .. 512` or a non-integer `n` is not recognised as a wavelet by the consumers, which then stay unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [HaarWavelet](../../special-functions/HaarWavelet/), [WaveletPhi](../../special-functions/WaveletPhi/), [WaveletPsi](../../special-functions/WaveletPsi/), [WaveletFilterCoefficients](../../special-functions/WaveletFilterCoefficients/), [Piecewise](../../control-flow/Piecewise/), [Interpolation](../../functional-programming/Interpolation/), [NDSolve](../../numerical-calculus/NDSolve/), [NIntegrate](../../numerical-calculus/NIntegrate/)

- I. Daubechies, *Ten Lectures on Wavelets* (SIAM, 1992), ch. 6.
- Source: [`src/wavelets.c`](https://github.com/stblake/mathilda/blob/main/src/wavelets.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_nint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint.c)
- Tests: [`tests/test_wavelets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_wavelets.c)

## Notes & additional examples

### Notes

- `DaubechiesWavelet[n]` is an inert object for the orthogonal Daubechies wavelet with `n` vanishing moments (`2n` filter taps, `phi` supported on `[0, 2n - 1]`). `DaubechiesWavelet[]` evaluates to `DaubechiesWavelet[2]`.
- It is consumed by `WaveletPhi`, `WaveletPsi` and `WaveletFilterCoefficients`, which accept an integer `n` from 1 to 512. `DaubechiesWavelet[1]` has the Haar filter, but its `WaveletPhi`/`WaveletPsi` values come from the interpolated cascade rather than the exact step functions of `HaarWavelet[]`.
- Attributes: `Protected`.
