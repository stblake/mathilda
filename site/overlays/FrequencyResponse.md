### Worked examples

```mathematica
In[1]:= FrequencyResponse[TransferFunctionModel[1/(s + 1), s], {0, 1, 10}]  (* a continuous-time model is evaluated at s = I w *)
```

```mathematica
In[1]:= Abs[FrequencyResponse[TransferFunctionModel[1/(s + 1), s], {0, 1, 10}]]  (* the magnitude: 1/Sqrt[2] at the corner frequency *)
```

```mathematica
In[1]:= 20 Log10[Abs[FrequencyResponse[ButterworthFilterModel[{4, 2.}, s], {2., 20.}]]]  (* in decibels: -3 dB at the cutoff and -80 dB a decade above it for order 4 *)
```

```mathematica
In[1]:= FrequencyResponse[TransferFunctionModel[(z + 1)/(2 z), z, SamplingPeriod -> 1], 4]  (* an integer n samples n frequencies on [0, Pi/tau), as scipy freqz(worN=n) *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[NotchFilterModel[{0.5, 5}, z], {0., 0.45, 0.5, 0.55, 3.}]], 0.0001]  (* a discrete-time model is evaluated at z = E^(I w tau): a notch at 0.5 rad/sample *)
```

```mathematica
In[1]:= sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}]];  (* a digital Butterworth design as biquad sections *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[sos, {0., 0.6, 2.5}]], 0.0001]  (* sections are evaluated one by one and multiplied, as scipy sosfreqz *)
```

```mathematica
In[1]:= FrequencyResponse[TransferFunctionModel[1/(s + 1), s], NDArray[{0., 1., 10.}]]  (* an NDArray of frequencies gives an NDArray back *)
```

```mathematica
In[1]:= Compile[{{w, _Real, 1}}, Abs[FrequencyResponse[TransferFunctionModel[1/(s + 1), s], w]]][{0., 1., 10.}]  (* with the model a literal, the call compiles *)
```

### Notes

- `FrequencyResponse[sys, {w1, w2, ...}]` is `H(I w)` for a continuous-time
  model and `H(E^(I w tau))` for a discrete-time one, `w` in radians per unit
  time (radians per sample when `tau = 1`). Values are complex; in a plain
  list an entry with zero imaginary part prints as a real.
- `FrequencyResponse[sys, n]` (discrete-time models only) uses the grid
  `w_k = Pi k/(n tau)`, `k = 0, ..., n - 1`.
- The model must be single-input single-output with numeric coefficients:
  exact coefficients are converted to machine numbers, and a symbolic or MIMO
  model leaves the call unevaluated. A `SecondOrderSections` cascade is
  evaluated section by section without expanding.
- Horner evaluation of numerator and denominator in complex `double`
  arithmetic, `O(n (deg b + deg a))`. Packed and `NDArray` frequency lists are
  read from their buffers; the head compiles in `Compile[]` for a literal model
  and a real or integer frequency vector (or an integer `n`).
- scipy counterparts: `freqs`, `freqz`, `sosfreqz`, `freqs_zpk`; MATLAB
  `freqs`, `freqz`.
