# ComplexCepstrum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ComplexCepstrum[x]`**

gives {xhat, nd}: the complex cepstrum of x, computed from the unwrapped phase with the linear phase of nd samples of delay removed (cceps); ComplexCepstrum\[x, n\] uses n points.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

{xhat, nd}: the complex cepstrum and the removed linear-phase delay

```mathematica
In[1]:= ComplexCepstrum[{1., 0.5}]
Out[1]= {{-0.143841, 0.549306}, 0}
```

Computed on 8 points: close to the series Log[1 + z/2] = z/2 - z^2/8 + z^3/24 - ...

```mathematica
In[2]:= Round[First[ComplexCepstrum[{1., 0.5}, 8]], 0.0001]
Out[2]= {-0.0005, 0.5002, -0.1251, 0.0417, -0.0156, 0.0063, -0.0026, 0.0011}
```

A one-sample delay is taken out as linear phase and reported in nd

```mathematica
In[3]:= Last[ComplexCepstrum[{0., 1., 0.5, 0., 0., 0., 0., 0.}]]
Out[3]= -1
```

A minimum-phase signal keeps its cepstrum at nonnegative quefrencies

```mathematica
In[4]:= {xh, nd} = ComplexCepstrum[{2., 1., 0.5, 0.25}]
Out[4]= {{0.644743, 0.506477, 0.127706, 0.0428293}, 0}
```

Unlike the power cepstrum, the complex cepstrum is invertible

```mathematica
In[5]:= InverseComplexCepstrum[xh, nd]
Out[5]= {2.0, 1.0, 0.5, 0.25}
```

An echo of gain 1/2 after 3 samples: terms at multiples of 3

```mathematica
In[6]:= {c, d} = ComplexCepstrum[N[Join[{1, 0, 0, 1/2}, ConstantArray[0, 12]]]]; Round[c, 0.001]
Out[6]= {0.0, 0.0, -0.003, 0.5, 0.0, 0.001, -0.125, 0.0, 0.0, 0.042, 0.0, 0.0, -0.016, 0.0, 0.0, 0.006}
```

Liftering out those terms removes the echo (homomorphic deconvolution)

```mathematica
In[7]:= Round[InverseComplexCepstrum[ReplacePart[c, Thread[{4, 7, 10, 13, 16} -> 0.]], d], 0.001]
Out[7]= {1.0, 0.0, -0.003, 0.0, 0.0, 0.001, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}
```

NDArray input is read in place; the pair comes back as a List

```mathematica
In[8]:= ComplexCepstrum[NDArray[{2., 1., 0.5, 0.25}]]
Out[8]= {{0.644743, 0.506477, 0.127706, 0.0428293}, 0}
```

## Implementation notes

**Algorithm.** `builtin_complex_cepstrum` ports MATLAB `cceps`. The real signal (rank 1, via `sig_buf_ingest`) is zero-padded or truncated to `n` points and transformed by `sig_fft_c2c`. A bin that is exactly zero issues `ComplexCepstrum::zero` and declines. The phase `ArcTan` of each bin is unwrapped as `numpy.unwrap` / MATLAB `rcunwrap` do (a `2 Pi` correction only where a jump reaches `Pi`), then the linear phase is removed: `nd = Round[phi[nh]/Pi]` with `nh = Ceiling[n/2]`, `phi_k -= Pi nd k/nh`. The bins become `Log[Abs[X]] + I phi`, the inverse transform is taken, and the real part divided by `n` is `xhat`.

**Data structures.** One interleaved complex buffer transformed forward and back in place and a phase array; the result is `List[xhat, nd]`, a packed real vector (built by `sig_emit_vec` without a presentation source) and a machine integer.

**Complexity / limits.** Two FFTs: `O(n log n)`. Machine precision, real input only. The vector-plus-integer answer is not one tensor, so the head is in the `EXEMPT` table of `tools/compile_coverage.py`; its inverse compiles.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim, R. W. Schafer and T. G. Stockham, *Nonlinear filtering of multiplied and convolved signals*, Proc. IEEE **56** (1968) 1264-1291.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
- D. G. Childers, D. P. Skinner and R. C. Kemerait, *The cepstrum: a guide to processing*, Proc. IEEE **65** (1977) 1428-1443.
- Source: [`src/signal/spectral2.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectral2.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral2.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral2.c)

## Notes & additional examples

### Notes

- MATLAB `cceps`: `xhat = Re[InverseFourier[Log[Abs[X]] + I phi]]` with `X` the DFT of `x` (zero-padded or truncated to `n` points) and `phi` the unwrapped phase after removing the linear phase `Pi nd k/Ceiling[n/2]`, `nd = Round[phi[[Ceiling[n/2] + 1]]/Pi]`.
- Position `k` is quefrency `k - 1`; negative quefrencies wrap to the end of the list, as in any circular cepstrum. Choose `n` well above the signal length to limit aliasing of the slowly decaying cepstrum.
- A DFT bin that is exactly zero has no logarithm: `ComplexCepstrum::zero` is issued and the call stays unevaluated (for example `{1., 1.}`, whose transform vanishes at Nyquist).
- The input must be real. The answer pairs a real vector with an integer, so it is always a List and the head is exempt from `Compile[]`; its inverse `InverseComplexCepstrum` compiles.
- See also: `InverseComplexCepstrum`, `CepstrumArray` (the power cepstrum), `PhaseUnwrap`.
