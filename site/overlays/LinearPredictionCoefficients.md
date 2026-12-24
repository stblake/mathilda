### Worked examples

```mathematica
In[1]:= x = Table[0.9^t Cos[0.5 t], {t, 0, 63}];  (* a damped cosine, an exact AR(2) sequence *)
```

```mathematica
In[1]:= {1, -2 0.9 Cos[0.5], 0.81}  (* the true predictor of that sequence *)
```

```mathematica
In[1]:= Chop[LinearPredictionCoefficients[x, 2, Method -> "Covariance"]]  (* the covariance method recovers it exactly, with zero error *)
```

```mathematica
In[1]:= LinearPredictionCoefficients[x, 2]  (* the default autocorrelation method windows the data, which biases a short record *)
```

```mathematica
In[1]:= LinearPredictionCoefficients[x, 2, Method -> "Burg"]  (* the Burg method fits forward and backward prediction together, which pulls a damped record toward the unit circle *)
```

```mathematica
In[1]:= a = First[LinearPredictionCoefficients[x, 2, Method -> "Covariance"]];  (* keep the exact predictor *)
```

```mathematica
In[1]:= Chop[Max[Abs[ListCorrelate[Reverse[a], x]]]]  (* the prediction-error filter whitens the sequence completely *)
```

```mathematica
In[1]:= Round[LinearPredictionCoefficients[Table[Sin[0.3 t] + 0.1 Cos[2.1 t], {t, 0, 99}], 4, Method -> "Burg"], 0.0001]  (* two sinusoids need order 4; the predictor's roots sit on the unit circle *)
```

```mathematica
In[1]:= LinearPredictionCoefficients[NDArray[x], 2] == LinearPredictionCoefficients[x, 2]  (* an NDArray signal is read from its buffer *)
```

### Notes

- The result is `{a, e}`: `a = {1, a1, ..., ap}` is the prediction-error filter (`x[t] + a1 x[t-1] + ... + ap x[t-p]`) and `e` is the prediction-error power.
- `Method -> "Autocorrelation"` (default) applies `LevinsonDurbin` to the biased autocorrelation `Sum[x[t] x[t + l]]/n`, as MATLAB `lpc`/`aryule` do. `"Burg"` is MATLAB `arburg` and `"Covariance"` is MATLAB `arcov`, a least-squares fit over the `n - p` fully observed equations by Householder QR.
- The signal must be longer than `p` (than `2 p` for `"Covariance"`), else `::len`. An unknown method gives `::optx`.
- Machine precision only, from plain, packed or `NDArray` real vectors. The result pairs a vector with a scalar, so the head is not lowered in `Compile[]`.
