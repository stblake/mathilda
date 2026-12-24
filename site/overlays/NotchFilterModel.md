### Worked examples

```mathematica
In[1]:= NotchFilterModel[{0.5, 5}, z]  (* a second-order notch at 0.5 rad/sample with quality factor 5 *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[NotchFilterModel[{0.5, 5}, z], {0., 0.45, 0.5, 0.55, 3.}]], 0.0001]  (* unit gain away from w0, zero at w0, -3 dB width w0/Q = 0.1 *)
```

```mathematica
In[1]:= Abs[TransferFunctionZeros[NotchFilterModel[{0.5, 5}, z]]]  (* the zero pair sits on the unit circle at angle w0 *)
```

```mathematica
In[1]:= NotchFilterModel[{2 Pi 60/1000, 30}, z]  (* a 60 Hz hum notch for data sampled at 1000 Hz: w0 = 2 Pi f0/fs *)
```

```mathematica
In[1]:= Max[Abs[Take[RecurrenceFilter[NotchFilterModel[{0.5, 5}, z], Table[Sin[0.5 k], {k, 0, 299}]], -50]]]  (* a tone at w0 is removed once the transient has decayed *)
```

```mathematica
In[1]:= ToSecondOrderSections[NotchFilterModel[{0.5, 5}, z]]  (* one biquad section *)
```

### Notes

- `NotchFilterModel[{w0, Q}]` is scipy `iirnotch(w0/Pi, Q)`: `w0` in radians
  per sample (`0 < w0 < Pi`; scipy's normalised frequency times `Pi`), `Q > 0`,
  `-3 dB` bandwidth `w0/Q`. With a sample rate `fs`, a notch at `f0` Hz is
  `w0 = 2 Pi f0/fs`.
- The design: `beta = Tan[w0/(2 Q)]`, `g = 1/(1 + beta)`,
  `H(z) = g (z^2 - 2 Cos[w0] z + 1)/(z^2 - 2 g Cos[w0] z + (2 g - 1))`. The
  result is a `TransferFunctionModel` with `SamplingPeriod -> 1` in the variable
  given as second argument (default `\[FormalZ]`); its polynomials are built
  directly in canonical form, so construction costs microseconds.
- Use it with `RecurrenceFilter`, `ZeroPhaseFilter`, `FrequencyResponse`,
  `ToSecondOrderSections`. An invalid `{w0, Q}` issues
  `NotchFilterModel::spec`. MATLAB counterpart: `iirnotch`.
