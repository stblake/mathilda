### Worked examples

```mathematica
In[1]:= {xh, nd} = ComplexCepstrum[{2., 1., 0.5, 0.25}];  (* the complex cepstrum of a short signal *)
```

```mathematica
In[1]:= InverseComplexCepstrum[xh, nd]  (* the signal back *)
```

```mathematica
In[1]:= Round[InverseComplexCepstrum[{0., 0.5, -0.125, 0.0417, -0.0156, 0.0063, -0.0026, 0.0011}, 0], 0.0001]  (* a truncated series for Log[1 + z/2] gives back about {1, 0.5} *)
```

```mathematica
In[1]:= {c, d} = ComplexCepstrum[{0., 1., 0.5, 0., 0., 0., 0., 0.}]; Chop[InverseComplexCepstrum[c, d]]  (* the delay nd restores the linear phase, so the shift returns *)
```

```mathematica
In[1]:= Chop[InverseComplexCepstrum[c, 0]]  (* with nd = 0 the delay is lost and the signal comes back unshifted *)
```

```mathematica
In[1]:= {c2, d2} = ComplexCepstrum[N[Join[{1, 0, 0, 1/2}, ConstantArray[0, 12]]]];  (* a signal with an echo after 3 samples *)
```

```mathematica
In[1]:= Round[InverseComplexCepstrum[ReplacePart[c2, Thread[{4, 7, 10, 13, 16} -> 0.]], d2], 0.001]  (* zeroing the echo quefrencies before inverting removes the echo *)
```

```mathematica
In[1]:= InverseComplexCepstrum[NDArray[xh], nd]  (* an NDArray cepstrum gives an NDArray signal *)
```

### Notes

- MATLAB `icceps`: `x = Re[InverseFourier[Exp[Fourier[xhat] + I Pi nd k/Ceiling[n/2]]]]`, the exact inverse of `ComplexCepstrum` for the same length `n` and delay `nd`.
- The result has the length of `xhat`; there is no separate length argument.
- Machine precision; real input only. Plain, packed and `NDArray` cepstra give the same bits, and the head compiles in `Compile[]` (an array and an integer delay).
- See also: `ComplexCepstrum`, `CepstrumArray`.
