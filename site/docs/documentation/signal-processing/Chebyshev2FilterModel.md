# Chebyshev2FilterModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Chebyshev2FilterModel[n]`**

designs an analog lowpass Chebyshev type II (stopband gain 1 - 1/Sqrt\[2\]) filter of order n with a -3 dB cutoff of 1; Chebyshev2FilterModel\[{n, wc}\] puts the cutoff at wc; {"Lowpass" | "Highpass", n, wc} and {"Bandpass" | "Bandstop", n, {w1, w2}} give the band types; {"Lowpass", {wp, ws}, {ap, as}}, {"Highpass", {ws, wp}, {as, ap}}, {"Bandpass", {ws1, wp1, wp2, ws2}, {as, ap}} and {"Bandstop", {wp1, ws1, ws2, wp2}, {ap, as}} choose the least order meeting the attenuations (dB). A second argument names the variable. The result is a TransferFunctionModel.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The order-3 inverse Chebyshev lowpass: finite zeros in the stopband

```mathematica
In[1]:= Chebyshev2FilterModel[3, s]
Out[1]= TransferFunctionModel[{{{1.09971 (1.90933 + s^2)}}, {{(1.76996 + s) (1.18631 + 0.670246 s + s^2)}}}, s]
```

Flat passband, -3 dB at 1, stopband gain at most 1 - 1/Sqrt[2]

```mathematica
In[2]:= Round[Abs[FrequencyResponse[Chebyshev2FilterModel[3, s], {0., 1., 2., 10.}]], 0.0001]
Out[2]= {1.0, 0.7071, 0.2762, 0.1072}
```

The zeros are on the imaginary axis

```mathematica
In[3]:= TransferFunctionZeros[Chebyshev2FilterModel[4, s]]
Out[3]= {{{0.0 - 1.20048*I, 0.0 + 1.20048*I, 0.0 - 2.89823*I, 0.0 + 2.89823*I}}}
```

A highpass design

```mathematica
In[4]:= Chebyshev2FilterModel[{"Highpass", 2, 1.}, s]
Out[4]= TransferFunctionModel[{{{1.0 (0.234495 + s^2)}}, {{0.800616 + 1.06407 s + s^2}}}, s]
```

The least order with 1 dB loss to 1 and 40 dB attenuation from 2

```mathematica
In[5]:= c2 = Chebyshev2FilterModel[{"Lowpass", {1., 2.}, {1., 40.}}, s];
```

Order 5, passband edge met exactly

```mathematica
In[6]:= {Length[ZeroPoleGain[c2][[2]]], Round[20 Log10[Abs[FrequencyResponse[c2, {1., 2.}]]], 0.01]}
Out[6]= {5, {-1.0, -44.16}}
```

A bandpass design of order 4 from the order-2 prototype

```mathematica
In[7]:= Chebyshev2FilterModel[{"Bandpass", 2, {1., 4.}}, s]
Out[7]= TransferFunctionModel[{{{0.292893 (0.347578 + s^2) (46.0328 + s^2)}}, {{(1.02302 + 0.812057 s + s^2) (15.6399 + 3.17513 s + s^2)}}}, s]
```

## Implementation notes

**Algorithm.** `design_head` parses the specification with `parse_spec` (an order `n`, `{n, wc}`, `{type, n, wc}`, `{type, n, {w1, w2}}`, or a minimum-order form `{type, {freqs..}, {att..}}`), designs a zero-pole-gain prototype and transforms it: `sig_lp2lp`, `sig_lp2hp`, `sig_lp2bp` (centre `Sqrt[w1 w2]`, width `w2 - w1`) and `sig_lp2bs`, ports of scipy's `lp2*_zpk` in `src/signal/sig_iirdesign.c`. `model_from_zpk` writes the result as `k * Product[real factors]` over `Product[real factors]` (`factors`: a real root as `v - r`, a conjugate pair within `10^-8` relative as `v^2 - 2 Re(p) v + |p|^2`), evaluated and wrapped as `TransferFunctionModel[{{{num}}, {{den}}}, v]`. The prototype is `sig_cheb2ap(n, rs)` (scipy `cheb2ap`): zeros `I/Sin[m Pi/(2n)]` on the imaginary axis, poles the reciprocals of the elliptically mapped Butterworth poles. By order the stopband gain is `1 - 1/Sqrt[2]` (`rs = 20 Log10[2 + Sqrt[2]]`) and `design_order` rescales by `Cosh[ArcCosh[1/eps_s]/n]` so the response is -3 dB at `wc`. The minimum-order forms use scipy `cheb2ord` (the same order formula as Chebyshev I, then the natural frequency `1/Cosh[ArcCosh[Sqrt[(GS - 1)/(GP - 1)]]/n]` so the passband edge meets `ap` exactly).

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
  stopband gain is `1 - 1/Sqrt[2]` (an attenuation of `20 Log10[2 + Sqrt[2]]`,
  about 10.7 dB) and the design is scaled so the response is -3 dB at `wc`; the
  minimum-order forms meet `ap` exactly at the passband edge and use `as` as the
  stopband attenuation.
- Ported from scipy `cheb2ap` (zeros on the imaginary axis, poles the
  reciprocals of Chebyshev I poles), the `lp2*_zpk` transforms, and `cheb2ord`.
- Corresponds to scipy `cheby2(..., analog=True)` / `cheb2ord`, and to MATLAB
  `cheby2(..., 's')` / `cheb2ord`. Machine precision; the result is an analog
  `TransferFunctionModel`.
