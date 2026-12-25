# PronyFit

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PronyFit[h, {nb, na}]`**

gives the discrete-time TransferFunctionModel with numerator order nb and denominator order na whose impulse response fits h by Prony's method (prony); Method -\> "SteiglitzMcBride" refines it by five Steiglitz-McBride iterations (stmcb).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A geometric impulse response is a one-pole model, z/(z - 0.5)

```mathematica
In[1]:= PronyFit[Table[0.5^t, {t, 0, 9}], {0, 1}] /. \[FormalZ] -> z
Out[1]= TransferFunctionModel[{{{0.0 + 1.0 z}}, -0.5 + 1.0 z}, z, SamplingPeriod -> 1]
```

The impulse response of two real poles

```mathematica
In[2]:= h = Table[0.8^t + (-0.5)^t, {t, 0, 15}];
```

Fit a model with a first-order numerator and a second-order denominator

```mathematica
In[3]:= sys = PronyFit[h, {1, 2}];
```

The poles come back exactly

```mathematica
In[4]:= Chop[TransferFunctionPoles[sys]]
Out[4]= {{{0.8, -0.5}}}
```

And the fitted model reproduces the response

```mathematica
In[5]:= Round[First[OutputResponse[sys, UnitVector[8, 1]]] - Take[h, 8], 10.^-12]
Out[5]= {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}
```

A damped cosine gives a complex pole pair at 0.9 Exp[+-0.5 I]

```mathematica
In[6]:= PronyFit[Table[0.9^t Cos[0.5 t], {t, 0, 19}], {1, 2}] /. \[FormalZ] -> z
Out[6]= TransferFunctionModel[{{{0.0 - 0.789824 z + 1.0 z^2}}, 0.81 - 1.57965 z + 1.0 z^2}, z, SamplingPeriod -> 1]
```

A one-pole response with a small disturbance

```mathematica
In[7]:= hn = Table[0.8^t + 0.01 Sin[3 t], {t, 0, 19}];
```

Steiglitz-McBride iterations refine Prony's pole toward 0.8

```mathematica
In[8]:= Chop[{TransferFunctionPoles[PronyFit[hn, {0, 1}]], TransferFunctionPoles[PronyFit[hn, {0, 1}, Method -> "SteiglitzMcBride"]]}]
Out[8]= {{{{0.79938}}}, {{{0.799962}}}}
```

An NDArray response is read from its buffer

```mathematica
In[9]:= PronyFit[NDArray[Table[0.5^t, {t, 0, 9}]], {0, 1}] === PronyFit[Table[0.5^t, {t, 0, 9}], {0, 1}]
Out[9]= True
```

## Implementation notes

**Algorithm.** `builtin_prony_fit` strips `Method`, reads the orders `{nb, na}` and the response `h` (`sig_buf_ingest`, rank 1). The static `prony` follows MATLAB's `prony`. With `H` the lower-triangular Toeplitz matrix of `h`, the denominator solves the overdetermined system `H[nb+1..K, 1..na] a' = -H[nb+1..K, 0]` by Householder-QR least squares (`sig_lstsq`), where `K + 1 = Length[h]` must exceed `Max[nb, na] + 1` (`::len`). The numerator is `b = a H[0..nb, 0..na]^T`, the first `nb + 1` samples of `a * h`. With `Method -> "SteiglitzMcBride"` it then runs five iterations of MATLAB's `stmcb` for an impulse input. Each iteration prefilters `h` and the impulse by `1/A` (`allpole`, the direct recursion of `filter(1, a, x)`), assembles `[-C1 C2]` from convolution matrices of the two prefiltered sequences, and re-solves the joint least-squares problem for `a` and `b`. Iterating this way approaches the output-error minimum. `zmodel` writes the coefficients into `TransferFunctionModel[{{{B}}, A}, \[FormalZ], SamplingPeriod -> 1]` in positive powers of `z`, padded to the common degree `Max[nb, na]`.

**Data structures.** The response buffer and a dense row-major `(K - nb) x na` least-squares matrix for Prony. For Steiglitz–McBride, two `L`-double prefiltered sequences, an impulse, and a dense `L x (na + nb + 1)` matrix, rebuilt each iteration. The coefficients are emitted as machine reals inside `Plus`/`Times`/`Power` polynomials.

**Complexity / limits.** Prony costs `O(L na^2)` for the QR. Each Steiglitz–McBride iteration costs `O(L na)` for the prefilters plus `O(L (na + nb)^2)` for the QR. A rank-deficient system declines, and an unknown `Method` gives `::optx`. The fit is not constrained to be stable. Real machine-precision input only. The answer is a model, not an array, so `tools/compile_coverage.py` records it as not compilable.

**Attributes:** `Protected`.

## References

- T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987).
- K. Steiglitz and L. E. McBride, *A technique for the identification of linear systems*, IEEE Trans. Automatic Control **10** (1965) 461-464.
- Source: [`src/signal/sysid.c`](https://github.com/stblake/mathilda/blob/main/src/signal/sysid.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_sysid.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_sysid.c)

## Notes & additional examples

### Notes

- `PronyFit[h, {nb, na}]` fits `B(z)/A(z)` with `B` of order `nb` and monic `A` of order `na` to the impulse response `h`, returned as a discrete-time `TransferFunctionModel` in `\[FormalZ]` with `SamplingPeriod -> 1`, in positive powers of `z`. `h` needs more than `Max[nb, na] + 1` samples (else `::len`).
- `Method -> "Prony"` (default) is MATLAB's `prony`. The denominator comes from a least-squares solve (Householder QR) of the equations past sample `nb`, and the numerator is `A` convolved with the head of `h`. `Method -> "SteiglitzMcBride"` starts there and runs five Steiglitz–McBride iterations, as MATLAB `stmcb(h, nb, na)` does, which minimises the output error rather than the equation error.
- The coefficients are machine reals. Use `TransferFunctionPoles`, `TransferFunctionZeros`, `OutputResponse` and `FrequencyResponse` on the result.
- Input may be a plain, packed or `NDArray` real vector. The answer is a model, not an array, so the head is not lowered in `Compile[]`.
