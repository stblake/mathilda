### Worked examples

```mathematica
In[1]:= LevinsonDurbin[{1, 0.5, 0.25}, 2]  (* the autocorrelation of an AR(1) process with pole 0.5: one nonzero coefficient *)
```

```mathematica
In[1]:= LevinsonDurbin[{2., 1.2, 0.5, 0.1}, 3]  (* the order-3 predictor {1, a1, a2, a3}, the prediction error and the reflection coefficients *)
```

```mathematica
In[1]:= Chop[LevinsonDurbin[0.9^Range[0, 4], 4]]  (* higher orders than the process needs give zero coefficients *)
```

```mathematica
In[1]:= {a, err, refl} = LevinsonDurbin[{4., 2., 0.5}, 2];  (* destructure the three parts *)
```

```mathematica
In[1]:= Chop[ToeplitzMatrix[{4., 2.}] . Rest[a] + {2., 0.5}]  (* the predictor solves the Yule-Walker equations R a = -r *)
```

```mathematica
In[1]:= Chop[err - {4., 2., 0.5} . a]  (* the prediction error is r . a *)
```

```mathematica
In[1]:= LevinsonDurbin[{1, 1/2, 1/4}, 2]  (* exact input is numericalised: the result is always machine precision *)
```

```mathematica
In[1]:= x = Table[0.9^t Cos[0.5 t], {t, 0, 63}];  (* a damped cosine *)
```

```mathematica
In[1]:= First[LevinsonDurbin[Table[x[[1 ;; 64 - l]] . x[[1 + l ;; 64]], {l, 0, 2}]/64, 2]] == First[LinearPredictionCoefficients[x, 2]]  (* with the biased autocorrelation it is the default method of LinearPredictionCoefficients *)
```

### Notes

- `r` is a real autocorrelation sequence `{r0, r1, ...}` with at least `p + 1` values (else `::len`) and `r0 != 0`. The result is `{a, e, k}`: `a = {1, a1, ..., ap}` with the prediction-error filter `x[t] + a1 x[t-1] + ... + ap x[t-p]`, `e` the final prediction-error power, and `k` the `p` reflection (PARCOR) coefficients, `k[[m]]` being the value of `am` at step `m`.
- The recursion is the classic `O(p^2)` Levinson–Durbin solution of the Toeplitz Yule–Walker system, using MATLAB's `levinson` conventions; scipy's `solve_toeplitz` solves the same system. `|k| < 1` at every step exactly when `r` is positive definite.
- Packed and `NDArray` input are read from the buffer; exact numbers are numericalised. Symbolic entries leave the call unevaluated. The result is a mixed triple, so `LevinsonDurbin` is not lowered in `Compile[]`.
