### Worked examples

```mathematica
In[1]:= BesselFilterModel[3, s]  (* the order-3 lowpass: c0/theta_3(w s), theta_n the reverse Bessel polynomial, expanded *)
```

```mathematica
In[1]:= BesselFilterModel[{3, 2.}, s]  (* the cutoff moved to 2 *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[BesselFilterModel[4, s], {0., 1., 3.}]], 0.0001]  (* magnitude normalised: -3 dB at the cutoff *)
```

```mathematica
In[1]:= GroupDelay[BesselFilterModel[5, s], {0., 0.5, 1.}]  (* a maximally flat group delay through the passband *)
```

```mathematica
In[1]:= TransferFunctionPoles[BesselFilterModel[3, s]]  (* the poles of the normalised design *)
```

```mathematica
In[1]:= BesselFilterModel[{"Highpass", 2, 1.}, s]  (* a highpass design, factored *)
```

```mathematica
In[1]:= x = Table[UnitStep[k - 10], {k, 0, 39}];  (* a step, to compare overshoot *)
```

```mathematica
In[1]:= Round[{Max[RecurrenceFilter[ToDiscreteTimeModel[BesselFilterModel[{4, 0.5}, s], 1, z], x]], Max[RecurrenceFilter[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.5}, s], 1, z], x]]}, 0.001]  (* a Bessel step response barely overshoots; a Butterworth one rings *)
```

### Notes

- Specifications by order only: `n`, `{n, wc}`, `{"Lowpass" | "Highpass", n,
  wc}`, `{"Bandpass" | "Bandstop", n, {w1, w2}}`. The minimum-order forms of the
  other design heads are not available for Bessel filters (there is no
  attenuation-based order formula) and leave the call unevaluated with a
  `BesselFilterModel::spec` message.
- Normalisation is by magnitude (scipy `norm='mag'`): `wc` is the -3 dB
  frequency. The lowpass is `c0/theta_n(w s/wc)` with integer coefficients
  `c_k = (2n - k)!/(2^(n-k) k! (n-k)!)` and `w` the -3 dB point of the unscaled
  polynomial, found by the secant method; other band types go through the
  prototype poles (companion-matrix roots of `theta_n`) and the `lp2*_zpk`
  transforms.
- Orders 1 to 25. Corresponds to scipy `bessel(..., analog=True, norm='mag')`
  and MATLAB `besself` (which normalises the delay instead).
- Thomson's design trades selectivity for a nearly constant group delay, so a
  step or pulse passes with little overshoot.
