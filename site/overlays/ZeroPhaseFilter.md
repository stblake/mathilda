### Worked examples

```mathematica
In[1]:= imp = N[UnitVector[21, 11]];  (* a unit impulse at the centre of 21 samples *)
```

```mathematica
In[1]:= Round[ZeroPhaseFilter[{{1, -0.5}, {0.5}}, imp][[8 ;; 14]], 0.0001]  (* the forward-backward response is symmetric about the impulse: zero phase *)
```

```mathematica
In[1]:= Round[RecurrenceFilter[{{1, -0.5}, {0.5}}, imp][[8 ;; 14]], 0.0001]  (* one causal pass of the same filter lags behind the impulse *)
```

```mathematica
In[1]:= ZeroPhaseFilter[{{1, -0.5}, {0.5}}, {1., 1., 1., 1., 1., 1., 1., 1.}]  (* steady-state initial conditions pass a constant unchanged, ends included *)
```

```mathematica
In[1]:= ZeroPhaseFilter[{{1, -0.5}, {0.5}}, Range[8.]]  (* the default odd extension 2 x[0] - x[k] nearly preserves a ramp *)
```

```mathematica
In[1]:= ZeroPhaseFilter[{{1, -0.5}, {0.5}}, Range[8.], Padding -> "Fixed"]  (* a constant extension bends the ends towards the edge values *)
```

```mathematica
In[1]:= ZeroPhaseFilter[{{1, -0.5}, {0.5}}, Range[8.], Method -> "Gustafsson"]  (* the initial conditions of Gustafsson's method instead of padding *)
```

```mathematica
In[1]:= sig = N[Sin[2 Pi Range[0, 63]/32] + 0.3 (-1)^Range[0, 63]]; sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 1.}], 1, z]];  (* a sine with a Nyquist-rate disturbance, and a Butterworth design as sections *)
```

```mathematica
In[1]:= {Max[Abs[ZeroPhaseFilter[sos, sig] - N[Sin[2 Pi Range[0, 63]/32]]][[10 ;; 54]]], Max[Abs[RecurrenceFilter[sos, sig] - N[Sin[2 Pi Range[0, 63]/32]]][[10 ;; 54]]]}  (* zero phase recovers the sine; one causal pass is off by its phase lag *)
```

### Notes

- This is `scipy.signal.filtfilt` and MATLAB's `filtfilt` (and `sosfiltfilt` when the first
  argument is `SecondOrderSections`); the coefficient pair is `RecurrenceFilter`'s
  `{α, β}`, **denominator first**. The magnitude response is squared and the phase is zero.
- `Padding -> "Odd"` (default), `"Reflected"` (scipy `padtype="even"`), `"Fixed"`
  (`"constant"`) or `None`; `PaddingSize` defaults to `3 Max[Length[α], Length[β]]`,
  scipy's `padlen`. Each pass starts from the steady state `lfilter_zi` scaled by the first
  sample it sees. The signal must be longer than the padding (`::len`).
- `Method -> "Gustafsson"` is scipy's `method="gust"` (real coefficients only);
  `ImpulseResponseLength -> n` solves only for the signal's ends (`irlen`). A filter with a
  pole at `z = 1` has no steady state (`::zi`) and needs the Gustafsson method.
- A matrix is time x channels: each column is filtered. Machine precision; complex
  coefficients or data give a complex result.
- Surfaces: plain, packed and `NDArray` input; `ZeroPhaseFilter[{a, b}, x]` compiles with up
  to three option rules.
