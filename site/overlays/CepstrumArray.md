### Worked examples

```mathematica
In[1]:= CepstrumArray[{1., 2., 3., 4.}]  (* the power cepstrum: Abs[InverseFourier[Log[Abs[Fourier[x]]^2]]]^2 *)
```

```mathematica
In[1]:= e = N[Join[{1, 0, 0, 1/2}, ConstantArray[0, 12]]];  (* an impulse with an echo of gain 1/2 after 3 samples *)
```

```mathematica
In[1]:= Round[CepstrumArray[e], 0.001]  (* the echo shows as a cepstral peak at quefrency 3 (position 4) and its mirror *)
```

```mathematica
In[1]:= Ordering[Take[CepstrumArray[e], {2, 8}], -1]  (* reading the echo delay off the largest nonzero-quefrency term *)
```

```mathematica
In[1]:= CepstrumArray[{1, 2, 3, 4}, FourierParameters -> {0, 1}]  (* the Fourier convention of both transforms can be changed *)
```

```mathematica
In[1]:= CepstrumArray[NDArray[{1., 2., 3., 4.}]]  (* an NDArray signal gives an NDArray result *)
```

### Notes

- The default `FourierParameters -> {1, -1}` applies to both transforms (forward unnormalised, inverse scaled by `1/n`). Position `k` is quefrency `k - 1` samples.
- A spectral bin that is exactly zero has no logarithm: `CepstrumArray::zero` is issued and the call stays unevaluated (for example a constant signal).
- The power cepstrum discards phase; for the invertible complex cepstrum (MATLAB `cceps`) use `ComplexCepstrum` and `InverseComplexCepstrum`.
- Machine precision; plain, packed and `NDArray` inputs agree bit for bit and the head compiles in `Compile[]`.
