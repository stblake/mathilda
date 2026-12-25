# ButterworthFilterModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ButterworthFilterModel[n]`**

designs an analog lowpass Butterworth filter of order n with a -3 dB cutoff of 1; ButterworthFilterModel\[{n, wc}\] puts the cutoff at wc; {"Lowpass" | "Highpass", n, wc} and {"Bandpass" | "Bandstop", n, {w1, w2}} give the band types; {"Lowpass", {wp, ws}, {ap, as}}, {"Highpass", {ws, wp}, {as, ap}}, {"Bandpass", {ws1, wp1, wp2, ws2}, {as, ap}} and {"Bandstop", {wp1, ws1, ws2, wp2}, {ap, as}} choose the least order meeting the attenuations (dB). A second argument names the variable. The result is a TransferFunctionModel.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The order-3 lowpass prototype, factored into real linear and quadratic factors

```mathematica
In[1]:= ButterworthFilterModel[3, s]
Out[1]= TransferFunctionModel[{{{1.0}}, {{(1.0 + s) (1.0 + 1.0 s + s^2)}}}, s]
```

Order 4 with the -3 dB cutoff at 2

```mathematica
In[2]:= ButterworthFilterModel[{4, 2.}, s]
Out[2]= TransferFunctionModel[{{{16.0}}, {{(4.0 + 1.53073 s + s^2) (4.0 + 3.69552 s + s^2)}}}, s]
```

A highpass design

```mathematica
In[3]:= ButterworthFilterModel[{"Highpass", 2, 1.}, s]
Out[3]= TransferFunctionModel[{{{1.0 s^2}}, {{1.0 + 1.41421 s + s^2}}}, s]
```

A bandpass design: order-2 prototype centred on Sqrt[1 4] = 2 with width 3

```mathematica
In[4]:= ButterworthFilterModel[{"Bandpass", 2, {1., 4.}}, s]
Out[4]= TransferFunctionModel[{{{9.0 s^2}}, {{(1.29166 + 1.0356 s + s^2) (12.3871 + 3.20704 s + s^2)}}}, s]
```

The least order with at most 1 dB loss below 1 and at least 40 dB above 2

```mathematica
In[5]:= bw = ButterworthFilterModel[{"Lowpass", {1., 2.}, {1., 40.}}, s];
```

Order 8, with the passband edge met exactly

```mathematica
In[6]:= {Length[ZeroPoleGain[bw][[2]]], Round[20 Log10[Abs[FrequencyResponse[bw, {1., 2.}]]], 0.01]}
Out[6]= {8, {-1.0, -42.3}}
```

A digital lowpass at 0.6 rad/sample, by the prewarped bilinear transform

```mathematica
In[7]:= d = ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}];
```

As biquad sections; the zero pair at z = -1 gives the exact (1, 2, 1) rows

```mathematica
In[8]:= sos = ToSecondOrderSections[d]
Out[8]= SecondOrderSections[{{0.00412163, 0.00824325, 0.00412163, 1.0, -1.08478, 0.314353}, {1.0, 2.0, 1.0, 1.0, -1.35737, 0.64463}}, SamplingPeriod -> 1]
```

A slow tone plus a fast one

```mathematica
In[9]:= x = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 63}];
```

Forward-backward filtering removes the fast tone with no phase shift

```mathematica
In[10]:= Round[Take[ZeroPhaseFilter[sos, x], {30, 34}] - Take[Table[Sin[0.2 k], {k, 0, 63}], {30, 34}], 0.001]
Out[10]= {0.0, 0.0, 0.0, 0.0, 0.0}
```

## Implementation notes

**Algorithm.** `design_head` parses the specification with `parse_spec` (an order `n`, `{n, wc}`, `{type, n, wc}`, `{type, n, {w1, w2}}`, or a minimum-order form `{type, {freqs..}, {att..}}`), designs a zero-pole-gain prototype and transforms it: `sig_lp2lp`, `sig_lp2hp`, `sig_lp2bp` (centre `Sqrt[w1 w2]`, width `w2 - w1`) and `sig_lp2bs`, ports of scipy's `lp2*_zpk` in `src/signal/sig_iirdesign.c`. `model_from_zpk` writes the result as `k * Product[real factors]` over `Product[real factors]` (`factors`: a real root as `v - r`, a conjugate pair within `10^-8` relative as `v^2 - 2 Re(p) v + |p|^2`), evaluated and wrapped as `TransferFunctionModel[{{{num}}, {{den}}}, v]`. The prototype is `sig_buttap` (poles `-E^(I Pi m/(2n))`, `m = -n+1, -n+3, ..., n-1`, on the unit circle). By order the transform uses `wc` directly (-3 dB). The minimum-order forms follow scipy `buttord`: the natural frequency ratio `nat` of the band edges (the band types reduce to one lowpass ratio; the bandstop forms centre the band on the stopband edges) gives `n = Ceiling[Log10[(GS - 1)/(GP - 1)]/(2 Log10[nat])]`, `GP = 10^(ap/10)`, `GS = 10^(as/10)`, and the cutoff `W0 = (GP - 1)^(-1/(2n))` places the passband edge exactly at `ap`.

**Data structures.** The prototype is a `SigZPK`: interleaved complex zero and pole arrays and a real gain, grown in place by the band transforms. The output keeps the factored form, which the C model reader in `lti.c` later roots factor by factor.

**Complexity / limits.** `O(n)` for the prototype and transforms, `O(n^2)` for conjugate pairing, at order `n` (1 to 200). Machine precision only; an invalid specification issues `::spec` through `mth_message` and stays unevaluated (a symbolic specification stays unevaluated silently). The result is analog: `ToDiscreteTimeModel` and `ToSecondOrderSections` make it digital.

**Attributes:** `Protected`.

## References

- S. Butterworth, *On the theory of filter amplifiers*, Experimental Wireless and the Wireless Engineer **7** (1930) 536-541.
- T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987) (Butterworth, Chebyshev, elliptic and Bessel prototypes; order selection; frequency transformations).
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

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
