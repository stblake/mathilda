# Chebyshev1FilterModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Chebyshev1FilterModel[n]`**

designs an analog lowpass Chebyshev type I (3.0103 dB ripple) filter of order n with a -3 dB cutoff of 1; Chebyshev1FilterModel\[{n, wc}\] puts the cutoff at wc; {"Lowpass" | "Highpass", n, wc} and {"Bandpass" | "Bandstop", n, {w1, w2}} give the band types; {"Lowpass", {wp, ws}, {ap, as}}, {"Highpass", {ws, wp}, {as, ap}}, {"Bandpass", {ws1, wp1, wp2, ws2}, {as, ap}} and {"Bandstop", {wp1, ws1, ws2, wp2}, {ap, as}} choose the least order meeting the attenuations (dB). A second argument names the variable. The result is a TransferFunctionModel.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The order-3 lowpass, factored into real factors

```mathematica
In[1]:= Chebyshev1FilterModel[3, s]
Out[1]= TransferFunctionModel[{{{0.25}}, {{(0.298036 + s) (0.838825 + 0.298036 s + s^2)}}}, s]
```

An odd order has unit DC gain; the ripple is 3.0103 dB and the cutoff -3 dB point is 1

```mathematica
In[2]:= Round[Abs[FrequencyResponse[Chebyshev1FilterModel[3, s], {0., 0.5, 1., 2.}]], 0.0001]
Out[2]= {1.0, 0.7071, 0.7071, 0.0384}
```

An even order starts at the bottom of the ripple

```mathematica
In[3]:= Round[Abs[FrequencyResponse[Chebyshev1FilterModel[4, s], {0., 0.5, 1., 2.}]], 0.0001]
Out[3]= {0.7071, 0.8944, 0.7071, 0.0103}
```

A highpass design with cutoff 2

```mathematica
In[4]:= Chebyshev1FilterModel[{"Highpass", 3, 2.}, s]
Out[4]= TransferFunctionModel[{{{1.0 s^3}}, {{(6.7106 + s) (4.76857 + 0.710603 s + s^2)}}}, s]
```

The least order with 0.5 dB ripple to 1 and 40 dB attenuation from 1.5

```mathematica
In[5]:= c1 = Chebyshev1FilterModel[{"Lowpass", {1., 1.5}, {0.5, 40.}}, s];
```

Order 7; the passband ripple equals the specified 0.5 dB

```mathematica
In[6]:= {Length[ZeroPoleGain[c1][[2]]], Round[20 Log10[Abs[FrequencyResponse[c1, {1., 1.5}]]], 0.01]}
Out[6]= {7, {-0.5, -43.36}}
```

The same specification needs a much higher Butterworth order

```mathematica
In[7]:= Length[ZeroPoleGain[ButterworthFilterModel[{"Lowpass", {1., 1.5}, {0.5, 40.}}, s]][[2]]]
Out[7]= 14
```

A digital design at 0.5 rad/sample as biquad sections

```mathematica
In[8]:= ToSecondOrderSections[ToDiscreteTimeModel[Chebyshev1FilterModel[{4, 0.5}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.5}]]
Out[8]= SecondOrderSections[{{0.000431353, 0.000862705, 0.000431353, 1.0, -1.76675, 0.812444}, {1.0, 2.0, 1.0, 1.0, -1.70761, 0.921234}}, SamplingPeriod -> 1]
```

## Implementation notes

**Algorithm.** `design_head` parses the specification with `parse_spec` (an order `n`, `{n, wc}`, `{type, n, wc}`, `{type, n, {w1, w2}}`, or a minimum-order form `{type, {freqs..}, {att..}}`), designs a zero-pole-gain prototype and transforms it: `sig_lp2lp`, `sig_lp2hp`, `sig_lp2bp` (centre `Sqrt[w1 w2]`, width `w2 - w1`) and `sig_lp2bs`, ports of scipy's `lp2*_zpk` in `src/signal/sig_iirdesign.c`. `model_from_zpk` writes the result as `k * Product[real factors]` over `Product[real factors]` (`factors`: a real root as `v - r`, a conjugate pair within `10^-8` relative as `v^2 - 2 Re(p) v + |p|^2`), evaluated and wrapped as `TransferFunctionModel[{{{num}}, {{den}}}, v]`. The prototype is `sig_cheb1ap(n, rp)`, a port of scipy `cheb1ap`: Butterworth angles mapped onto an ellipse (`mu = ArcSinh[1/eps]/n`), gain adjusted so even orders have DC gain `1/Sqrt[1 + eps^2]`. By order the ripple is 3.0103 dB (`eps = 1`), so the ripple edge is the -3 dB point `wc`; the minimum-order forms use `ap` as the ripple and scipy `cheb1ord`'s `n = Ceiling[ArcCosh[Sqrt[(GS - 1)/(GP - 1)]]/ArcCosh[nat]]`, with the passband edge as the prototype's unit frequency.

**Data structures.** The prototype is a `SigZPK`: interleaved complex zero and pole arrays and a real gain, grown in place by the band transforms. The output keeps the factored form, which the C model reader in `lti.c` later roots factor by factor.

**Complexity / limits.** `O(n)` for the prototype and transforms, `O(n^2)` for conjugate pairing, at order `n` (1 to 200). Machine precision only; an invalid specification issues `::spec` through `mth_message` and stays unevaluated (a symbolic specification stays unevaluated silently). The result is analog: `ToDiscreteTimeModel` and `ToSecondOrderSections` make it digital.

**Attributes:** `Protected`.

## References

- T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987) (Butterworth, Chebyshev, elliptic and Bessel prototypes; order selection; frequency transformations).
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)

## Notes & additional examples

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
