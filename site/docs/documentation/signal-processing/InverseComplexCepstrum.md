# InverseComplexCepstrum

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`InverseComplexCepstrum[xhat, nd]`**

inverts ComplexCepstrum (icceps).

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The complex cepstrum of a short signal

```mathematica
In[1]:= {xh, nd} = ComplexCepstrum[{2., 1., 0.5, 0.25}];
```

The signal back

```mathematica
In[2]:= InverseComplexCepstrum[xh, nd]
Out[2]= {2.0, 1.0, 0.5, 0.25}
```

A truncated series for Log[1 + z/2] gives back about {1, 0.5}

```mathematica
In[3]:= Round[InverseComplexCepstrum[{0., 0.5, -0.125, 0.0417, -0.0156, 0.0063, -0.0026, 0.0011}, 0], 0.0001]
Out[3]= {1.0005, 0.5, 0.0, 0.0, 0.0, 0.0001, 0.0, 0.0}
```

The delay nd restores the linear phase, so the shift returns

```mathematica
In[4]:= {c, d} = ComplexCepstrum[{0., 1., 0.5, 0., 0., 0., 0., 0.}]; Chop[InverseComplexCepstrum[c, d]]
Out[4]= {0, 1.0, 0.5, 0, 0, 0, 0, 0}
```

With nd = 0 the delay is lost and the signal comes back unshifted

```mathematica
In[5]:= Chop[InverseComplexCepstrum[c, 0]]
Out[5]= {1.0, 0.5, 0, 0, 0, 0, 0, 0}
```

A signal with an echo after 3 samples

```mathematica
In[6]:= {c2, d2} = ComplexCepstrum[N[Join[{1, 0, 0, 1/2}, ConstantArray[0, 12]]]];
```

Zeroing the echo quefrencies before inverting removes the echo

```mathematica
In[7]:= Round[InverseComplexCepstrum[ReplacePart[c2, Thread[{4, 7, 10, 13, 16} -> 0.]], d2], 0.001]
Out[7]= {1.0, 0.0, -0.003, 0.0, 0.0, 0.001, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}
```

An NDArray cepstrum gives an NDArray signal

```mathematica
In[8]:= InverseComplexCepstrum[NDArray[xh], nd]
Out[8]= NDArray[{2.0, 1.0, 0.5, 0.25}]
```

## Implementation notes

**Algorithm.** `builtin_inverse_complex_cepstrum` ports MATLAB `icceps`. It reads the delay `nd` with `sig_scalar_int`, ingests `xhat` (real, rank 1), transforms it with `sig_fft_c2c`, adds the linear phase `Pi nd k/Ceiling[n/2]` back to the imaginary part, exponentiates each bin (`Exp[re] (Cos[im] + I Sin[im])`), inverts the transform and returns the real part divided by `n`.

**Data structures.** One interleaved complex buffer of `2n` doubles; the result is emitted by `sig_emit_vec` in the presentation of `xhat` (an `NDArray` for an `NDArray`).

**Complexity / limits.** Two FFTs: `O(n log n)`. Machine precision only. Compiled through the `A_NDFNV` row `ai` (an array and an integer).

**Attributes:** `Protected`.

## References

- A. V. Oppenheim, R. W. Schafer and T. G. Stockham, *Nonlinear filtering of multiplied and convolved signals*, Proc. IEEE **56** (1968) 1264-1291.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
- Source: [`src/signal/spectral2.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectral2.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)

## Notes & additional examples

### Notes

- MATLAB `icceps`: `x = Re[InverseFourier[Exp[Fourier[xhat] + I Pi nd k/Ceiling[n/2]]]]`, the exact inverse of `ComplexCepstrum` for the same length `n` and delay `nd`.
- The result has the length of `xhat`; there is no separate length argument.
- Machine precision; real input only. Plain, packed and `NDArray` cepstra give the same bits, and the head compiles in `Compile[]` (an array and an integer delay).
- See also: `ComplexCepstrum`, `CepstrumArray`.
