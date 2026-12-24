### Worked examples

```mathematica
In[1]:= ButterworthFilterModel[3, s]  (* the order-3 lowpass prototype, factored into real linear and quadratic factors *)
```

```mathematica
In[1]:= ButterworthFilterModel[{4, 2.}, s]  (* order 4 with the -3 dB cutoff at 2 *)
```

```mathematica
In[1]:= ButterworthFilterModel[{"Highpass", 2, 1.}, s]  (* a highpass design *)
```

```mathematica
In[1]:= ButterworthFilterModel[{"Bandpass", 2, {1., 4.}}, s]  (* a bandpass design: order-2 prototype centred on Sqrt[1 4] = 2 with width 3 *)
```

```mathematica
In[1]:= bw = ButterworthFilterModel[{"Lowpass", {1., 2.}, {1., 40.}}, s];  (* the least order with at most 1 dB loss below 1 and at least 40 dB above 2 *)
```

```mathematica
In[1]:= {Length[ZeroPoleGain[bw][[2]]], Round[20 Log10[Abs[FrequencyResponse[bw, {1., 2.}]]], 0.01]}  (* order 8, with the passband edge met exactly *)
```

```mathematica
In[1]:= d = ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}];  (* a digital lowpass at 0.6 rad/sample, by the prewarped bilinear transform *)
```

```mathematica
In[1]:= sos = ToSecondOrderSections[d]  (* as biquad sections; the zero pair at z = -1 gives the exact (1, 2, 1) rows *)
```

```mathematica
In[1]:= x = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 63}];  (* a slow tone plus a fast one *)
```

```mathematica
In[1]:= Round[Take[ZeroPhaseFilter[sos, x], {30, 34}] - Take[Table[Sin[0.2 k], {k, 0, 63}], {30, 34}], 0.001]  (* forward-backward filtering removes the fast tone with no phase shift *)
```

### Notes

- Specifications: `n` or `{n, wc}` (lowpass, `wc` default 1),
  `{"Lowpass" | "Highpass", n, wc}`, `{"Bandpass" | "Bandstop", n, {w1, w2}}`
  (prototype of order `n`, centre `Sqrt[w1 w2]`, width `w2 - w1`, so the
  result has order `2 n`), and the minimum-order forms
  `{"Lowpass", {wp, ws}, {ap, as}}`, `{"Highpass", {ws, wp}, {as, ap}}`,
  `{"Bandpass", {ws1, wp1, wp2, ws2}, {as, ap}}`,
  `{"Bandstop", {wp1, ws1, ws2, wp2}, {ap, as}}` with attenuations in dB.
- Frequencies are analog, in radians per unit time; `wc` is the -3 dB point.
  The result is a continuous-time `TransferFunctionModel` in the variable given
  as second argument (default `\[FormalS]`), with machine coefficients.
- For a digital filter, discretise with `ToDiscreteTimeModel` (prewarp with
  `"CriticalFrequency" -> wc` so the cutoff lands at `wc` radians per sample)
  and filter through `ToSecondOrderSections`, which stays well conditioned at
  high order.
- Corresponds to scipy `butter(..., analog=True)` / `buttord`, and to MATLAB
  `butter(..., 's')` / `buttord`. An invalid specification issues
  `ButterworthFilterModel::spec` and stays unevaluated.
