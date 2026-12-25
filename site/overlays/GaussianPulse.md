### Worked examples

```mathematica
In[1]:= GaussianPulse[{-0.2, -0.1, 0., 0.1, 0.2}, 5, 0.5]  (* a 5 Hz carrier under a Gaussian envelope, 50% fractional bandwidth *)
```

```mathematica
In[1]:= GaussianPulse[{-0.2, -0.1, 0., 0.1, 0.2}, 5, 0.5, "Envelope"]  (* the envelope alone *)
```

```mathematica
In[1]:= GaussianPulse[{-0.15, -0.05, 0.05, 0.15}, 5, 0.5, "Quadrature"]  (* the sine-modulated quadrature component *)
```

```mathematica
In[1]:= GaussianPulse[0.1, 5, 0.5, ReferenceLevel -> -3]  (* the bandwidth measured at -3 dB instead of -6 dB gives a shorter pulse *)
```

```mathematica
In[1]:= GaussianPulse[1/10, 5, 1/2]  (* exact input is numericalised *)
```

```mathematica
In[1]:= p = GaussianPulse[Range[-1, 1 - 1/64, 1/64], 8, 0.5];  (* 128 samples at 64 samples per second, carrier 8 Hz *)
```

```mathematica
In[1]:= Ordering[Abs[Fourier[p]][[;; 64]], -1] - 1  (* the spectrum peaks at bin 16, which is 8 Hz at 0.5 Hz per bin *)
```

```mathematica
In[1]:= GaussianPulse[NDArray[{0., 0.1}], 5, 0.5]  (* an NDArray of times stays an NDArray *)
```

```mathematica
In[1]:= Compile[{{v, _Real, 1}}, GaussianPulse[v, 5., 0.5]][{0., 0.1}]  (* a time vector compiles *)
```

### Notes

- `GaussianPulse[t, fc, bw]` is `Exp[-a t^2] Cos[2 Pi fc t]`, with `a = -(Pi fc bw)^2/(4 Log[10^(ref/20)])` chosen so the spectrum is `ref` dB down (`ReferenceLevel`, default `-6`) at `fc (1 ± bw/2)`. `bw` is the fractional bandwidth.
- The fourth argument picks `"InPhase"` (default, the cosine part), `"Quadrature"` (`Exp[-a t^2] Sin[2 Pi fc t]`) or `"Envelope"` (`Exp[-a t^2]`).
- This is `scipy.signal.gausspulse(t, fc, bw, bwr)` with `retquad`/`retenv` replaced by the part argument, and MATLAB `gauspuls`. scipy's `tpr` cutoff-time mode is not provided.
- Requires `fc >= 0`, `bw > 0`, `ReferenceLevel < 0` (else `GaussianPulse::args`). Machine precision. A packed list or `NDArray` of times is one pass; `Compile[]` lowers a time-vector argument and a scalar `t` (`fc` and `bw` may be run-time scalars), with the same values bit for bit.
