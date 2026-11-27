# WaveletPhi

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WaveletPhi[wave, x]`**

the scaling function phi(x) of the wavelet family wave (HaarWavelet\[\], DaubechiesWavelet\[n\]). Daubechies phi is the cascade's exact values on the dyadic grid of spacing 2^-MaxRecursion (default 8), linearly interpolated; a symbolic x gives Piecewise\[{{InterpolatingFunction\[..\]\[x\], 0 \<= x \<= 2n-1}}, 0\].

<details>
<summary>Notes</summary>

Options: MaxRecursion -\> Automatic, WorkingPrecision -\> MachinePrecision.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The D4 scaling function at a machine point

```mathematica
In[1]:= WaveletPhi[DaubechiesWavelet[2], 1.3]
Out[1]= 0.340674
```

The same point at 30 digits

```mathematica
In[2]:= WaveletPhi[DaubechiesWavelet[2], 13/10, WorkingPrecision -> 30]
Out[2]= 0.340673773911678362639366427692
```

The values at the integers, (1 + Sqrt[3])/2 and (1 - Sqrt[3])/2

```mathematica
In[3]:= WaveletPhi[DaubechiesWavelet[2], {0, 1, 2, 3}]
Out[3]= {0.0, 1.36603, -0.366025, 0.0}
```

A coarser dyadic grid changes the interpolated value

```mathematica
In[4]:= WaveletPhi[DaubechiesWavelet[2], 1.3, MaxRecursion -> 4]
Out[4]= 0.332356
```

Zero outside the support [0, 2n - 1]

```mathematica
In[5]:= WaveletPhi[DaubechiesWavelet[2], 5.]
Out[5]= 0.0
```

A symbolic argument gives a Piecewise interpolant with the same values

```mathematica
In[6]:= WaveletPhi[DaubechiesWavelet[2], x] /. x -> 1.3
Out[6]= 0.340674
```

Normalised to unit integral

```mathematica
In[7]:= NIntegrate[WaveletPhi[DaubechiesWavelet[4], x], {x, 0, 7}]
Out[7]= 1.0
```

The Haar scaling function is 1 on [0, 1)

```mathematica
In[8]:= WaveletPhi[HaarWavelet[], {-0.5, 0, 0.5, 1}]
Out[8]= {0.0, 1.0, 1.0, 0.0}
```

## Implementation notes

**Algorithm.** `builtin_waveletphi` is `wv_builtin(res, false)`. `wv_family` accepts `HaarWavelet[]` or `DaubechiesWavelet[n]` with `1 <= n <= 512`. `Indeterminate` returns `Indeterminate`, and the options `MaxRecursion` (default 8, at most 24) and `WorkingPrecision` are parsed. A `List` `x` is mapped element by element through `wv_point`, and a symbolic `x` goes to `wv_symbolic`. Haar values are the exact step function (`wv_haar_value`), returned as a Real. For Daubechies, The Daubechies filter (`wv_daubechies_filter`) is a spectral factorisation: the roots of `P(y) = Sum_(k<n) Binomial[n-1+k, k] y^k` are found by Durand-Kerner in MPFR complex arithmetic, mapped through `z + 1/z = 2 - 4y`, and the root with `|z| < 1` is kept. `h` is the reversed coefficient list of `(1 + z)^n Prod (z - z_j)`, normalised to `Sum h = 1`. Haar is `h = {1/2, 1/2}`. `wv_grid_build` gets `phi` at the integers from the two-scale eigenproblem with `Sum phi(k) = 1` (`wv_integer_values`, Gaussian elimination in MPFR). Each finer dyadic level comes from `phi(x) = 2 Sum h_k phi(2x - k)`, down to spacing `2^-MaxRecursion`, and `psi(x) = 2 Sum g_k phi(2x - k)` with `g_k = (-1)^k h_(1-k)`. A numeric `x` is linearly interpolated between grid points (`wv_interp_d` at machine precision, `wv_interp_mpfr` otherwise). A symbolic `x` gives `Piecewise` over an order-1 `InterpolatingFunction` of the grid (Haar gives an exact `Piecewise`).

**Data structures.** `WvGrid` holds `phi` on `[0, 2n - 1]` and `psi` on `[1 - n, n]`, each `(2n - 1) 2^J + 1` `mpfr_t` values plus `double` copies (`dphi`, `dpsi`) for the machine path. A one-entry memo `g_wv_memo`, keyed on `(n, MaxRecursion, precision)` and held under a lock while a value is read, makes repeated sampling (`NIntegrate`, `Plot`, `NDSolve`) cost one interpolation per point.

**Complexity / limits.** Building a grid costs `O(n 2^J)` multiply-adds per level at `prec + 32` bits, plus an `O(n^3)` solve for the integer values. With the grid memoised, a point costs one interpolation. The value is the piecewise-linear interpolant of the exact dyadic values, so its accuracy between grid points is set by `MaxRecursion`, not by `WorkingPrecision`. The output precision is the smaller of `WorkingPrecision` and the precision of `x`, so an exact `x` gives a machine number by default. The first argument is a wavelet object, so this head has no packed/`NDArray` or `Compile[]` surface.

**Attributes:** `Protected`.

## References

**See also:** [HaarWavelet](../../special-functions/HaarWavelet/), [DaubechiesWavelet](../../special-functions/DaubechiesWavelet/), [WaveletPsi](../../special-functions/WaveletPsi/), [WaveletFilterCoefficients](../../special-functions/WaveletFilterCoefficients/), [Piecewise](../../control-flow/Piecewise/), [Interpolation](../../functional-programming/Interpolation/), [NDSolve](../../numerical-calculus/NDSolve/), [NIntegrate](../../numerical-calculus/NIntegrate/)

- I. Daubechies, *Ten Lectures on Wavelets* (SIAM, 1992), ch. 6.
- Source: [`src/wavelets.c`](https://github.com/stblake/mathilda/blob/main/src/wavelets.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_nint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint.c)
- Tests: [`tests/test_wavelets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_wavelets.c)

## Notes & additional examples

### Notes

- Daubechies values are the cascade's exact values on the dyadic grid of spacing `2^-MaxRecursion` (default 8), linearly interpolated between grid points.
- The result precision is the smaller of `WorkingPrecision` and the precision of `x`. An exact `x` therefore gives a machine Real by default.
- A symbolic `x` returns `Piecewise[{{InterpolatingFunction[...][x], 0 <= x <= 2n - 1}}, 0]`, which can be used in `NIntegrate`, `Plot` or as `NDSolve` initial data. A `List` `x` is mapped element by element.
- Attributes: `Protected`. A wavelet object is not a number, so there is no packed-array or `Compile[]` surface.
