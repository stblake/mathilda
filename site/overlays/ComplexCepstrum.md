### Worked examples

```mathematica
In[1]:= ComplexCepstrum[{1., 0.5}]  (* {xhat, nd}: the complex cepstrum and the removed linear-phase delay *)
```

```mathematica
In[1]:= Round[First[ComplexCepstrum[{1., 0.5}, 8]], 0.0001]  (* computed on 8 points: close to the series Log[1 + z/2] = z/2 - z^2/8 + z^3/24 - ... *)
```

```mathematica
In[1]:= Last[ComplexCepstrum[{0., 1., 0.5, 0., 0., 0., 0., 0.}]]  (* a one-sample delay is taken out as linear phase and reported in nd *)
```

```mathematica
In[1]:= {xh, nd} = ComplexCepstrum[{2., 1., 0.5, 0.25}]  (* a minimum-phase signal keeps its cepstrum at nonnegative quefrencies *)
```

```mathematica
In[1]:= InverseComplexCepstrum[xh, nd]  (* unlike the power cepstrum, the complex cepstrum is invertible *)
```

```mathematica
In[1]:= {c, d} = ComplexCepstrum[N[Join[{1, 0, 0, 1/2}, ConstantArray[0, 12]]]]; Round[c, 0.001]  (* an echo of gain 1/2 after 3 samples: terms at multiples of 3 *)
```

```mathematica
In[1]:= Round[InverseComplexCepstrum[ReplacePart[c, Thread[{4, 7, 10, 13, 16} -> 0.]], d], 0.001]  (* liftering out those terms removes the echo (homomorphic deconvolution) *)
```

```mathematica
In[1]:= ComplexCepstrum[NDArray[{2., 1., 0.5, 0.25}]]  (* NDArray input is read in place; the pair comes back as a List *)
```

### Notes

- MATLAB `cceps`: `xhat = Re[InverseFourier[Log[Abs[X]] + I phi]]` with `X` the DFT of `x` (zero-padded or truncated to `n` points) and `phi` the unwrapped phase after removing the linear phase `Pi nd k/Ceiling[n/2]`, `nd = Round[phi[[Ceiling[n/2] + 1]]/Pi]`.
- Position `k` is quefrency `k - 1`; negative quefrencies wrap to the end of the list, as in any circular cepstrum. Choose `n` well above the signal length to limit aliasing of the slowly decaying cepstrum.
- A DFT bin that is exactly zero has no logarithm: `ComplexCepstrum::zero` is issued and the call stays unevaluated (for example `{1., 1.}`, whose transform vanishes at Nyquist).
- The input must be real. The answer pairs a real vector with an integer, so it is always a List and the head is exempt from `Compile[]`; its inverse `InverseComplexCepstrum` compiles.
- See also: `InverseComplexCepstrum`, `CepstrumArray` (the power cepstrum), `PhaseUnwrap`.
