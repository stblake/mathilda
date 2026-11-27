# WaveletPsi

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WaveletPsi[wave, x]`**

the wavelet function psi(x) = 2 Sum\_k g\_k phi(2x - k), g\_k = (-1)^k h\_(1-k), of HaarWavelet\[\] or DaubechiesWavelet\[n\] (support \[1-n, n\]); as WaveletPhi.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The D4 wavelet at a machine point

```mathematica
In[1]:= WaveletPsi[DaubechiesWavelet[2], 0.4]
Out[1]= 1.43068
```

Values at the integers of the support [1 - n, n]

```mathematica
In[2]:= WaveletPsi[DaubechiesWavelet[2], {-1, 0, 1, 2}]
Out[2]= {0.0, -0.366025, -1.36603, 0.0}
```

An exact point at 20 digits

```mathematica
In[3]:= WaveletPsi[DaubechiesWavelet[3], 1/2, WorkingPrecision -> 20]
Out[3]= 1.7011153546352360566
```

A finer grid

```mathematica
In[4]:= WaveletPsi[DaubechiesWavelet[2], 0.4, MaxRecursion -> 12]
Out[4]= 1.43082
```

Zero mean

```mathematica
In[5]:= Chop[NIntegrate[WaveletPsi[DaubechiesWavelet[2], x], {x, -1, 2}]]
Out[5]= 0
```

The Haar wavelet is 0 at its jumps

```mathematica
In[6]:= WaveletPsi[HaarWavelet[], {0.25, 0.5, 0.75, 1.5}]
Out[6]= {1.0, 0.0, -1.0, 0.0}
```

A symbolic Haar argument gives an exact Piecewise

```mathematica
In[7]:= WaveletPsi[HaarWavelet[], x]
Out[7]= Piecewise[{{-1, 1/2 < x < 1}, {1, 0 < x < 1/2}}, 0]
```

## Implementation notes

**Algorithm.** `builtin_waveletpsi` is `wv_builtin(res, true)`. `wv_family` accepts `HaarWavelet[]` or `DaubechiesWavelet[n]` with `1 <= n <= 512`. `Indeterminate` returns `Indeterminate`, and the options `MaxRecursion` (default 8, at most 24) and `WorkingPrecision` are parsed. A `List` `x` is mapped element by element through `wv_point`, and a symbolic `x` goes to `wv_symbolic`. Haar values are the exact step function (`wv_haar_value`), returned as a Real. For Daubechies, The Daubechies filter (`wv_daubechies_filter`) is a spectral factorisation: the roots of `P(y) = Sum_(k<n) Binomial[n-1+k, k] y^k` are found by Durand-Kerner in MPFR complex arithmetic, mapped through `z + 1/z = 2 - 4y`, and the root with `|z| < 1` is kept. `h` is the reversed coefficient list of `(1 + z)^n Prod (z - z_j)`, normalised to `Sum h = 1`. Haar is `h = {1/2, 1/2}`. `wv_grid_build` gets `phi` at the integers from the two-scale eigenproblem with `Sum phi(k) = 1` (`wv_integer_values`, Gaussian elimination in MPFR). Each finer dyadic level comes from `phi(x) = 2 Sum h_k phi(2x - k)`, down to spacing `2^-MaxRecursion`, and `psi(x) = 2 Sum g_k phi(2x - k)` with `g_k = (-1)^k h_(1-k)`. A numeric `x` is linearly interpolated between grid points (`wv_interp_d` at machine precision, `wv_interp_mpfr` otherwise). A symbolic `x` gives `Piecewise` over an order-1 `InterpolatingFunction` of the grid (Haar gives an exact `Piecewise`).

**Data structures.** `WvGrid` holds `phi` on `[0, 2n - 1]` and `psi` on `[1 - n, n]`, each `(2n - 1) 2^J + 1` `mpfr_t` values plus `double` copies (`dphi`, `dpsi`) for the machine path. A one-entry memo `g_wv_memo`, keyed on `(n, MaxRecursion, precision)` and held under a lock while a value is read, makes repeated sampling (`NIntegrate`, `Plot`, `NDSolve`) cost one interpolation per point.

**Complexity / limits.** Building a grid costs `O(n 2^J)` multiply-adds per level at `prec + 32` bits, plus an `O(n^3)` solve for the integer values. With the grid memoised, a point costs one interpolation. The value is the piecewise-linear interpolant of the exact dyadic values, so its accuracy between grid points is set by `MaxRecursion`, not by `WorkingPrecision`. The output precision is the smaller of `WorkingPrecision` and the precision of `x`, so an exact `x` gives a machine number by default. The first argument is a wavelet object, so this head has no packed/`NDArray` or `Compile[]` surface.

**Attributes:** `Protected`.

## References

**See also:** [HaarWavelet](../../special-functions/HaarWavelet/), [DaubechiesWavelet](../../special-functions/DaubechiesWavelet/), [WaveletPhi](../../special-functions/WaveletPhi/), [WaveletFilterCoefficients](../../special-functions/WaveletFilterCoefficients/), [Piecewise](../../control-flow/Piecewise/), [Interpolation](../../functional-programming/Interpolation/), [NDSolve](../../numerical-calculus/NDSolve/), [NIntegrate](../../numerical-calculus/NIntegrate/)

- I. Daubechies, *Ten Lectures on Wavelets* (SIAM, 1992), ch. 6.
- Source: [`src/wavelets.c`](https://github.com/stblake/mathilda/blob/main/src/wavelets.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_nint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint.c)
- Tests: [`tests/test_wavelets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_wavelets.c)

## Notes & additional examples

### Notes

- `WaveletPsi[wave, x]` is `psi(x) = 2 Sum g_k phi(2x - k)` with `g_k = (-1)^k h_(1-k)`, sampled on the same dyadic grid as `WaveletPhi` and linearly interpolated. It is supported on `[1 - n, n]`.
- Haar: `1` on `(0, 1/2)`, `-1` on `(1/2, 1)`, and `0` elsewhere, including `psi(0) = psi(1/2) = 0`.
- An `Indeterminate` argument returns `Indeterminate`.
- Attributes: `Protected`. A wavelet object is not a number, so there is no packed-array or `Compile[]` surface.
