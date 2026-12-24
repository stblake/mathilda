### Worked examples

```mathematica
In[1]:= EllipticFilterModel[3, s]  (* the order-3 elliptic (Cauer) lowpass, factored *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[EllipticFilterModel[3, s], {0., 1., 3.}]], 0.0001]  (* the response is -3 dB at 1, equiripple in both bands *)
```

```mathematica
In[1]:= TransferFunctionZeros[EllipticFilterModel[4, s]]  (* transmission zeros on the imaginary axis sharpen the transition *)
```

```mathematica
In[1]:= el = EllipticFilterModel[{"Lowpass", {1., 1.2}, {0.5, 40.}}, s];  (* a narrow transition band: 0.5 dB ripple to 1, 40 dB attenuation from 1.2 *)
```

```mathematica
In[1]:= {Length[ZeroPoleGain[el][[2]]], Round[20 Log10[Abs[FrequencyResponse[el, {1., 1.2}]]], 0.01]}  (* order 6 meets it *)
```

```mathematica
In[1]:= Table[Length[ZeroPoleGain[h[{"Lowpass", {1., 1.2}, {0.5, 40.}}, s]][[2]]], {h, {ButterworthFilterModel, Chebyshev1FilterModel, Chebyshev2FilterModel, EllipticFilterModel}}]  (* the orders each family needs for the same specification *)
```

```mathematica
In[1]:= EllipticFilterModel[{"Bandpass", 2, {1., 2.}}, s]  (* a bandpass design *)
```

### Notes

- Same specification forms as `ButterworthFilterModel`. By order, the
  passband ripple is 3.0103 dB and the stopband gain `1 - 1/Sqrt[2]`, with the
  -3 dB point at `wc`; the minimum-order forms use `ap` as the ripple and `as` as
  the minimum stopband attenuation.
- Ported from scipy `ellipap` (Orfanidis' formulation: the degree equation
  solved by its nome series, Jacobi elliptic functions and the complete
  integral `K` by the arithmetic-geometric mean, the inverse `sc` function by
  Landen's recursion) and `ellipord` (order from ratios of `K`).
- For a given specification the elliptic design has the least order of the
  four ripple families, at the cost of ripple in both bands and the least
  linear phase.
- Corresponds to scipy `ellip(..., analog=True)` / `ellipord`, and to MATLAB
  `ellip(..., 's')` / `ellipord`. Machine precision; the result is an analog
  `TransferFunctionModel`.
