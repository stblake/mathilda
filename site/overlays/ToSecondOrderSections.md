### Worked examples

```mathematica
In[1]:= d = ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}];  (* a digital Butterworth design, in factored form *)
```

```mathematica
In[1]:= sos = ToSecondOrderSections[d]  (* paired into two biquads; the gain goes to the first section *)
```

```mathematica
In[1]:= ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[8, s], 1., z]][[1, All, 1 ;; 3]]  (* every numerator of an order-8 design is exactly (1, 2, 1): the 8-fold zero at -1 is read from the factors, never re-rooted *)
```

```mathematica
In[1]:= ToSecondOrderSections[TransferFunctionModel[(z + 1)^2/(z^2 - z/2 + 1/4), z, SamplingPeriod -> 1]]  (* an exact model *)
```

```mathematica
In[1]:= ToSecondOrderSections[TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1]]  (* a first-order model is padded to one section *)
```

```mathematica
In[1]:= x = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 31}];  (* a short test signal *)
```

```mathematica
In[1]:= Max[Abs[RecurrenceFilter[sos, x] - RecurrenceFilter[d, x]]] < 10^-12  (* the cascade filters as the model does *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[sos, {0., 0.6, 2.5}]], 0.0001]  (* unit DC gain, -3 dB at 0.6 rad/sample *)
```

### Notes

- `ToSecondOrderSections[sys]` converts a discrete-time single-input
  single-output model to `SecondOrderSections[m, SamplingPeriod -> tau]`,
  pairing poles and zeros as scipy `zpk2sos` with `pairing='nearest'`: poles
  nearest the unit circle are paired first with their nearest zeros, and
  sections are ordered with those poles last.
- A machine model is rooted factor by factor (as the design heads and the
  bilinear `ToDiscreteTimeModel` write it, or directly from a `"ZeroPoleGain"`
  model), so repeated zeros stay exact. Other models take the coefficients,
  root them by companion-matrix eigenvalues (scipy `tf2zpk`), then pair.
- Continuous-time and symbolic models stay unevaluated; a `SecondOrderSections`
  argument is returned unchanged.
- scipy counterparts: `zpk2sos`, `tf2sos`, and `output='sos'` of the design
  functions; MATLAB `zp2sos`, `tf2sos`.
