### Worked examples

```mathematica
In[1]:= GroupDelay[TransferFunctionModel[1/(s + 1), s], {0, 1, 10}]  (* a continuous-time first-order lag has delay 1/(1 + w^2) *)
```

```mathematica
In[1]:= GroupDelay[TransferFunctionModel[1/z^3, z, SamplingPeriod -> 1], {0, 1, 2}]  (* a pure three-sample delay *)
```

```mathematica
In[1]:= GroupDelay[TransferFunctionModel[(z^2 + z + 1)/(3 z^2), z, SamplingPeriod -> 1], 4]  (* a symmetric FIR filter has constant delay, here one sample; n samples [0, Pi/tau) *)
```

```mathematica
In[1]:= GroupDelay[TransferFunctionModel[1/(z - 0.5), z, SamplingPeriod -> 0.1], {0, 10}]  (* delays are in time units: two samples at tau = 0.1 is 0.2 *)
```

```mathematica
In[1]:= {GroupDelay[BesselFilterModel[4, s], {0., 1.}], GroupDelay[ButterworthFilterModel[4, s], {0., 1.}]}  (* the Bessel design keeps its delay flat up to the cutoff, the Butterworth one does not *)
```

```mathematica
In[1]:= ap = TransferFunctionModel[(z^2 + 2 z + 3)/(3 z^2 + 2 z + 1), z, SamplingPeriod -> 1];  (* an allpass filter: unit magnitude, frequency-dependent delay *)
```

```mathematica
In[1]:= {Abs[FrequencyResponse[ap, {0., 1., 2.}]], GroupDelay[ap, {0., 1., 2.}]}  (* magnitude 1 everywhere, delay varying *)
```

```mathematica
In[1]:= sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}]];  (* a digital design as biquad sections *)
```

```mathematica
In[1]:= Round[GroupDelay[sos, {0., 0.3, 0.6}], 0.0001]  (* sections contribute additively, without expanding *)
```

### Notes

- `GroupDelay[sys, w]` is `-d arg H/d w`, for continuous-time models as well as
  discrete-time ones, in the time unit of the sampling period (samples when
  `tau = 1`). `GroupDelay[sys, n]` uses the grid `Pi k/(n tau)` of a
  discrete-time model.
- Computed analytically, not by differencing the phase: `d/dw log H = (B'/B -
  A'/A) dz/dw` with `dz/dw = I` or `I tau z`, the derivative polynomials formed
  once per call. At a zero of `H` on the evaluation contour the delay is
  undefined.
- The model must be SISO with numeric coefficients (or a `SecondOrderSections`
  cascade); a symbolic model leaves the call unevaluated. Packed and `NDArray`
  inputs are read from their buffers, and the head compiles for a literal model.
- scipy counterpart: `group_delay`; MATLAB
  `grpdelay`.
