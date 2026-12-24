### Worked examples

```mathematica
In[1]:= PeakFilterModel[{0.5, 5}, z]  (* a second-order resonator at 0.5 rad/sample with quality factor 5 *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[PeakFilterModel[{0.5, 5}, z], {0., 0.45, 0.5, 0.55, 3.}]], 0.0001]  (* unit gain at w0, zero gain at DC and Nyquist *)
```

```mathematica
In[1]:= Chop[FrequencyResponse[NotchFilterModel[{0.5, 5}, z], {0.3, 1.}] + FrequencyResponse[PeakFilterModel[{0.5, 5}, z], {0.3, 1.}]]  (* the peak and notch designs with the same w0 and Q are complementary: they sum to 1 *)
```

```mathematica
In[1]:= x = Table[Sin[0.1 k] + Sin[0.5 k], {k, 0, 399}];  (* two tones *)
```

```mathematica
In[1]:= Max[Abs[Take[RecurrenceFilter[PeakFilterModel[{0.5, 20}, z], x] - Table[Sin[0.5 k], {k, 0, 399}], -100]]]  (* a narrow peak keeps the tone at 0.5 and passes only about 3% of the other *)
```

```mathematica
In[1]:= TransferFunctionZeros[PeakFilterModel[{0.5, 5}, z]]  (* zeros at z = 1 and z = -1 *)
```

### Notes

- `PeakFilterModel[{w0, Q}]` is scipy `iirpeak(w0/Pi, Q)`: `w0` in radians per
  sample (`0 < w0 < Pi`), `-3 dB` bandwidth `w0/Q`.
- The design shares its denominator with `NotchFilterModel`:
  `H(z) = (1 - g) (z^2 - 1)/(z^2 - 2 g Cos[w0] z + (2 g - 1))`,
  `g = 1/(1 + Tan[w0/(2 Q)])`; the two are complementary.
- The result is a discrete-time `TransferFunctionModel` with `SamplingPeriod ->
  1`. MATLAB counterpart: `iirpeak`.
