### Worked examples

```mathematica
In[1]:= Chebyshev2FilterModel[3, s]  (* the order-3 inverse Chebyshev lowpass: finite zeros in the stopband *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[Chebyshev2FilterModel[3, s], {0., 1., 2., 10.}]], 0.0001]  (* flat passband, -3 dB at 1, stopband gain at most 1 - 1/Sqrt[2] *)
```

```mathematica
In[1]:= TransferFunctionZeros[Chebyshev2FilterModel[4, s]]  (* the zeros are on the imaginary axis *)
```

```mathematica
In[1]:= Chebyshev2FilterModel[{"Highpass", 2, 1.}, s]  (* a highpass design *)
```

```mathematica
In[1]:= c2 = Chebyshev2FilterModel[{"Lowpass", {1., 2.}, {1., 40.}}, s];  (* the least order with 1 dB loss to 1 and 40 dB attenuation from 2 *)
```

```mathematica
In[1]:= {Length[ZeroPoleGain[c2][[2]]], Round[20 Log10[Abs[FrequencyResponse[c2, {1., 2.}]]], 0.01]}  (* order 5, passband edge met exactly *)
```

```mathematica
In[1]:= Chebyshev2FilterModel[{"Bandpass", 2, {1., 4.}}, s]  (* a bandpass design of order 4 from the order-2 prototype *)
```

### Notes

- Same specification forms as `ButterworthFilterModel`. By order, the
  stopband gain is `1 - 1/Sqrt[2]` (an attenuation of `20 Log10[2 + Sqrt[2]]`,
  about 10.7 dB) and the design is scaled so the response is -3 dB at `wc`; the
  minimum-order forms meet `ap` exactly at the passband edge and use `as` as the
  stopband attenuation.
- Ported from scipy `cheb2ap` (zeros on the imaginary axis, poles the
  reciprocals of Chebyshev I poles), the `lp2*_zpk` transforms, and `cheb2ord`.
- Corresponds to scipy `cheby2(..., analog=True)` / `cheb2ord`, and to MATLAB
  `cheby2(..., 's')` / `cheb2ord`. Machine precision; the result is an analog
  `TransferFunctionModel`.
