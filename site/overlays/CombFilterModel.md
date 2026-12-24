### Worked examples

```mathematica
In[1]:= CombFilterModel[{Pi/4, 10}, z]  (* a notch comb of order 2 Pi/w0 = 8 *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[CombFilterModel[{Pi/4, 10}, z], Pi/4 {0, 0.5, 1, 1.5, 2, 3}]], 0.0001]  (* notches at every multiple of w0, unit gain halfway between *)
```

```mathematica
In[1]:= Sort[Round[Arg[First[First[TransferFunctionZeros[CombFilterModel[{Pi/4, 10}, z]]]]]/(Pi/4), 0.001]]  (* the 8 zeros are the 8th roots of unity *)
```

```mathematica
In[1]:= CombFilterModel[{"Peak", Pi/4, 10}, z]  (* the peaking comb *)
```

```mathematica
In[1]:= Round[Abs[FrequencyResponse[CombFilterModel[{"Peak", Pi/4, 10}, z], Pi/4 {0, 0.5, 1, 1.5}]], 0.0001]  (* as scipy with pass_zero=False: peaks midway between the multiples of w0, zeros on them *)
```

```mathematica
In[1]:= CombFilterModel[{2 Pi 50/1000, 30}, z]  (* removing 50 Hz mains hum and all its harmonics at fs = 1000 Hz *)
```

### Notes

- `CombFilterModel[{w0, Q}]` (or `{"Notch", w0, Q}`) and
  `CombFilterModel[{"Peak", w0, Q}]` are scipy `iircomb(w0/Pi, Q, ftype,
  pass_zero=False)`: `w0` in radians per sample, and `N = 2 Pi/w0` must be an
  integer (else `CombFilterModel::frac`).
- Both designs have numerator `b (1 - z^-N)`, so zeros at the `N`-th roots of
  unity (the multiples of `w0`). The notch comb has denominator `1 - a z^-N`,
  poles just inside those zeros; the peak comb has `1 + a z^-N`, poles at the
  odd multiples of `w0/2`, which is where its peaks are (scipy's
  `pass_zero=False` convention). `a = (1 - beta)/(1 + beta)` with
  `beta = Tan[N w0/(4 Q)]` sets the `-3 dB` width `w0/Q`.
- The result is a discrete-time `TransferFunctionModel` of order `N` with
  `SamplingPeriod -> 1`, built directly in canonical form. MATLAB counterpart:
  `iircomb`.
