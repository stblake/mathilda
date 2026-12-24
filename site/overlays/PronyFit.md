### Worked examples

```mathematica
In[1]:= PronyFit[Table[0.5^t, {t, 0, 9}], {0, 1}] /. \[FormalZ] -> z  (* a geometric impulse response is a one-pole model, z/(z - 0.5) *)
```

```mathematica
In[1]:= h = Table[0.8^t + (-0.5)^t, {t, 0, 15}];  (* the impulse response of two real poles *)
```

```mathematica
In[1]:= sys = PronyFit[h, {1, 2}];  (* fit a model with a first-order numerator and a second-order denominator *)
```

```mathematica
In[1]:= Chop[TransferFunctionPoles[sys]]  (* the poles come back exactly *)
```

```mathematica
In[1]:= Round[First[OutputResponse[sys, UnitVector[8, 1]]] - Take[h, 8], 10.^-12]  (* and the fitted model reproduces the response *)
```

```mathematica
In[1]:= PronyFit[Table[0.9^t Cos[0.5 t], {t, 0, 19}], {1, 2}] /. \[FormalZ] -> z  (* a damped cosine gives a complex pole pair at 0.9 Exp[+-0.5 I] *)
```

```mathematica
In[1]:= hn = Table[0.8^t + 0.01 Sin[3 t], {t, 0, 19}];  (* a one-pole response with a small disturbance *)
```

```mathematica
In[1]:= Chop[{TransferFunctionPoles[PronyFit[hn, {0, 1}]], TransferFunctionPoles[PronyFit[hn, {0, 1}, Method -> "SteiglitzMcBride"]]}]  (* Steiglitz-McBride iterations refine Prony's pole toward 0.8 *)
```

```mathematica
In[1]:= PronyFit[NDArray[Table[0.5^t, {t, 0, 9}]], {0, 1}] === PronyFit[Table[0.5^t, {t, 0, 9}], {0, 1}]  (* an NDArray response is read from its buffer *)
```

### Notes

- `PronyFit[h, {nb, na}]` fits `B(z)/A(z)` with `B` of order `nb` and monic `A` of order `na` to the impulse response `h`, returned as a discrete-time `TransferFunctionModel` in `\[FormalZ]` with `SamplingPeriod -> 1`, in positive powers of `z`. `h` needs more than `Max[nb, na] + 1` samples (else `::len`).
- `Method -> "Prony"` (default) is MATLAB's `prony`. The denominator comes from a least-squares solve (Householder QR) of the equations past sample `nb`, and the numerator is `A` convolved with the head of `h`. `Method -> "SteiglitzMcBride"` starts there and runs five Steiglitz–McBride iterations, as MATLAB `stmcb(h, nb, na)` does, which minimises the output error rather than the equation error.
- The coefficients are machine reals. Use `TransferFunctionPoles`, `TransferFunctionZeros`, `OutputResponse` and `FrequencyResponse` on the result.
- Input may be a plain, packed or `NDArray` real vector. The answer is a model, not an array, so the head is not lowered in `Compile[]`.
