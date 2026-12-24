### Worked examples

```mathematica
In[1]:= w = Range[0., Pi, Pi/16];  (* 17 frequencies from 0 to Nyquist *)
```

```mathematica
In[1]:= hw = (1 + 0.5 Exp[-I w])/(1 - 0.6 Exp[-I w]);  (* the frequency response of (1 + 0.5/z)/(1 - 0.6/z) *)
```

```mathematica
In[1]:= FrequencyResponseFit[{w, hw}, {1, 1}] /. \[FormalZ] -> z  (* the fit recovers the model *)
```

```mathematica
In[1]:= sys = FrequencyResponseFit[{w, hw}, {1, 1}];  (* keep the fitted model *)
```

```mathematica
In[1]:= Chop[{TransferFunctionPoles[sys], TransferFunctionZeros[sys]}]  (* its pole and zero *)
```

```mathematica
In[1]:= Round[Max[Abs[FrequencyResponse[sys, w] - hw]], 10.^-10]  (* its response matches the data *)
```

```mathematica
In[1]:= FrequencyResponseFit[{w/0.01, hw}, {1, 1}, SamplingPeriod -> 0.01] /. \[FormalZ] -> z  (* with a sampling period the frequencies are in radians per unit time *)
```

```mathematica
In[1]:= ws = Range[0.1, 10., 0.1];  (* frequencies for a continuous-time fit *)
```

```mathematica
In[1]:= FrequencyResponseFit[{ws, 2/(I ws + 1)}, {0, 1}, SamplingPeriod -> None] /. \[FormalS] -> s  (* with no sampling period the fit is a continuous-time model in s, here 2/(s + 1) *)
```

### Notes

- `FrequencyResponseFit[{w, h}, {nb, na}]` fits `B/A` (orders `nb`, `na`, `A` monic) to complex response samples `h` at real frequencies `w`. With the default `SamplingPeriod -> 1`, or any `tau`, the model is discrete time in `\[FormalZ]`, `w` is in radians per unit time, and `w tau` is the normalised frequency. This is MATLAB's `invfreqz`. `SamplingPeriod -> None` fits a continuous-time model in `\[FormalS]`, as MATLAB `invfreqs` does.
- The fit is the linear equation-error method: it minimises `Sum[Abs[B(w_f) - h_f A(w_f)]^2]` with unit weights by solving the real normal equations with LU and partial pivoting, as MATLAB's `R\Vd` does. There is no iterative output-error refinement, so noisy data biases the poles.
- The continuous-time columns are powers of `I w`, so high orders over wide frequency ranges become ill-conditioned; rescale the frequencies first.
- The answer is a `TransferFunctionModel`, not an array, so the head is not lowered in `Compile[]`. Machine precision only.
