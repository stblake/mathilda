### Worked examples

```mathematica
In[1]:= Chebyshev1FilterModel[3, s]  (* the order-3 lowpass, factored into real factors *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[Chebyshev1FilterModel[3, s], {0., 0.5, 1., 2.}]], 0.0001]  (* an odd order has unit DC gain; the ripple is 3.0103 dB and the cutoff -3 dB point is 1 *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[Chebyshev1FilterModel[4, s], {0., 0.5, 1., 2.}]], 0.0001]  (* an even order starts at the bottom of the ripple *)
```

```mathematica
In[1]:= Chebyshev1FilterModel[{"Highpass", 3, 2.}, s]  (* a highpass design with cutoff 2 *)
```

```mathematica
In[1]:= c1 = Chebyshev1FilterModel[{"Lowpass", {1., 1.5}, {0.5, 40.}}, s];  (* the least order with 0.5 dB ripple to 1 and 40 dB attenuation from 1.5 *)
```

```mathematica
In[1]:= {Length[ZeroPoleGain[c1][[2]]], Round[20 Log10[Abs[FrequencyResponse[c1, {1., 1.5}]]], 0.01]}  (* order 7; the passband ripple equals the specified 0.5 dB *)
```

```mathematica
In[1]:= Length[ZeroPoleGain[ButterworthFilterModel[{"Lowpass", {1., 1.5}, {0.5, 40.}}, s]][[2]]]  (* the same specification needs a much higher Butterworth order *)
```

```mathematica
In[1]:= ToSecondOrderSections[ToDiscreteTimeModel[Chebyshev1FilterModel[{4, 0.5}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.5}]]  (* a digital design at 0.5 rad/sample as biquad sections *)
```

### Notes

- Same specification forms as `ButterworthFilterModel`. By order, the
  passband ripple is 3.0103 dB (`epsilon = 1`), so the ripple floor coincides
  with the -3 dB cutoff `wc`; the minimum-order forms use the given passband
  attenuation `ap` as the ripple.
- Even orders have DC gain `1/Sqrt[1 + epsilon^2]`, odd orders 1.
- Prototype poles on an ellipse, from scipy `cheb1ap`; band transformation by
  `lp2lp_zpk` ... `lp2bs_zpk`; order selection as scipy `cheb1ord`.
- Corresponds to scipy `cheby1(..., analog=True)` / `cheb1ord`, and to MATLAB
  `cheby1(..., 's')` / `cheb1ord`. Machine precision; the result is an analog
  `TransferFunctionModel`.
