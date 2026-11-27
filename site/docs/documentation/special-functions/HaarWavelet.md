# HaarWavelet

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HaarWavelet[]`**

represents the Haar wavelet: phi = 1 on \[0, 1), psi = 1 on (0, 1/2)

<details>
<summary>Notes</summary>

and -1 on (1/2, 1).

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

An inert wavelet object

```mathematica
In[1]:= HaarWavelet[]
Out[1]= HaarWavelet[]
```

The scaling function as an exact Piecewise

```mathematica
In[2]:= WaveletPhi[HaarWavelet[], x]
Out[2]= Piecewise[{{1, 0 <= x < 1}}, 0]
```

The wavelet as an exact Piecewise

```mathematica
In[3]:= WaveletPsi[HaarWavelet[], x]
Out[3]= Piecewise[{{-1, 1/2 < x < 1}, {1, 0 < x < 1/2}}, 0]
```

1 on [0, 1), returned as Reals

```mathematica
In[4]:= WaveletPhi[HaarWavelet[], {-0.5, 0, 0.5, 1}]
Out[4]= {0.0, 1.0, 1.0, 0.0}
```

An exact point still gives a Real

```mathematica
In[5]:= WaveletPhi[HaarWavelet[], 1/2]
Out[5]= 1.0
```

The two-tap highpass filter

```mathematica
In[6]:= WaveletFilterCoefficients[HaarWavelet[], "PrimalHighpass"]
Out[6]= {{0, 0.5}, {1, -0.5}}
```

## Implementation notes

**Algorithm.** `HaarWavelet` has no evaluation rule of its own. `HaarWavelet[]` is an inert object, given the `Protected` attribute and a docstring in `wavelets_init`. `wv_family` recognises it as the `n = 1` family with the Haar flag set, so `WaveletPhi`/`WaveletPsi` return the exact step functions (`wv_haar_value`; a symbolic `x` gives a `Piecewise`), and `WaveletFilterCoefficients` returns `h = {1/2, 1/2}`.

**Data structures.** None: the object is the plain expression `HaarWavelet[]`.

**Complexity / limits.** Constant time. Only the zero-argument form `HaarWavelet[]` is recognised by the consumers.

**Attributes:** `Protected`.

## References

**See also:** [DaubechiesWavelet](../../special-functions/DaubechiesWavelet/), [WaveletPhi](../../special-functions/WaveletPhi/), [WaveletPsi](../../special-functions/WaveletPsi/), [WaveletFilterCoefficients](../../special-functions/WaveletFilterCoefficients/), [Piecewise](../../control-flow/Piecewise/), [Interpolation](../../functional-programming/Interpolation/), [NDSolve](../../numerical-calculus/NDSolve/), [NIntegrate](../../numerical-calculus/NIntegrate/)

- A. Haar, Zur Theorie der orthogonalen Funktionensysteme, *Math. Ann.* 69 (1910) 331-371.
- Source: [`src/wavelets.c`](https://github.com/stblake/mathilda/blob/main/src/wavelets.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_wavelets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_wavelets.c)

## Notes & additional examples

### Notes

- `HaarWavelet[]` represents the Haar wavelet. It has no evaluation rule of its own and is interpreted by `WaveletPhi`, `WaveletPsi` and `WaveletFilterCoefficients`.
- `phi = 1` on `[0, 1)`; `psi = 1` on `(0, 1/2)` and `-1` on `(1/2, 1)`, with `psi(0) = psi(1/2) = 0`. The lowpass filter is `{1/2, 1/2}`.
- Attributes: `Protected`.
