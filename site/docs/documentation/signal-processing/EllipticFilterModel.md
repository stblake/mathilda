# EllipticFilterModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EllipticFilterModel[n]`**

designs an analog lowpass elliptic (3.0103 dB ripple, stopband gain 1 - 1/Sqrt\[2\]) filter of order n with a -3 dB cutoff of 1; EllipticFilterModel\[{n, wc}\] puts the cutoff at wc; {"Lowpass" | "Highpass", n, wc} and {"Bandpass" | "Bandstop", n, {w1, w2}} give the band types; {"Lowpass", {wp, ws}, {ap, as}}, {"Highpass", {ws, wp}, {as, ap}}, {"Bandpass", {ws1, wp1, wp2, ws2}, {as, ap}} and {"Bandstop", {wp1, ws1, ws2, wp2}, {ap, as}} choose the least order meeting the attenuations (dB). A second argument names the variable. The result is a TransferFunctionModel.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The order-3 elliptic (Cauer) lowpass, factored

```mathematica
In[1]:= EllipticFilterModel[3, s]
Out[1]= TransferFunctionModel[{{{0.514719 (1.11438 + s^2)}}, {{(0.584255 + s) (0.981752 + 0.0695359 s + s^2)}}}, s]
```

The response is -3 dB at 1, equiripple in both bands

```mathematica
In[2]:= Round[Abs[FrequencyResponse[EllipticFilterModel[3, s], {0., 1., 3.}]], 0.0001]
Out[2]= {1.0, 0.7071, 0.1656}
```

Transmission zeros on the imaginary axis sharpen the transition

```mathematica
In[3]:= TransferFunctionZeros[EllipticFilterModel[4, s]]
Out[3]= {{{0.0 - 1.00782*I, 0.0 + 1.00782*I, 0.0 - 1.33832*I, 0.0 + 1.33832*I}}}
```

A narrow transition band: 0.5 dB ripple to 1, 40 dB attenuation from 1.2

```mathematica
In[4]:= el = EllipticFilterModel[{"Lowpass", {1., 1.2}, {0.5, 40.}}, s];
```

Order 6 meets it

```mathematica
In[5]:= {Length[ZeroPoleGain[el][[2]]], Round[20 Log10[Abs[FrequencyResponse[el, {1., 1.2}]]], 0.01]}
Out[5]= {6, {-0.5, -40.07}}
```

The orders each family needs for the same specification

```mathematica
In[6]:= Table[Length[ZeroPoleGain[h[{"Lowpass", {1., 1.2}, {0.5, 40.}}, s]][[2]]], {h, {ButterworthFilterModel, Chebyshev1FilterModel, Chebyshev2FilterModel, EllipticFilterModel}}]
Out[6]= {32, 11, 11, 6}
```

A bandpass design

```mathematica
In[7]:= EllipticFilterModel[{"Bandpass", 2, {1., 2.}}, s]
Out[7]= TransferFunctionModel[{{{0.292893 (0.742095 + s^2) (5.39015 + s^2)}}, {{(1.05886 + 0.157231 s + s^2) (3.77765 + 0.296982 s + s^2)}}}, s]
```

## Implementation notes

**Algorithm.** `design_head` parses the specification with `parse_spec` (an order `n`, `{n, wc}`, `{type, n, wc}`, `{type, n, {w1, w2}}`, or a minimum-order form `{type, {freqs..}, {att..}}`), designs a zero-pole-gain prototype and transforms it: `sig_lp2lp`, `sig_lp2hp`, `sig_lp2bp` (centre `Sqrt[w1 w2]`, width `w2 - w1`) and `sig_lp2bs`, ports of scipy's `lp2*_zpk` in `src/signal/sig_iirdesign.c`. `model_from_zpk` writes the result as `k * Product[real factors]` over `Product[real factors]` (`factors`: a real root as `v - r`, a conjugate pair within `10^-8` relative as `v^2 - 2 Re(p) v + |p|^2`), evaluated and wrapped as `TransferFunctionModel[{{{num}}, {{den}}}, v]`. The prototype is `sig_ellipap(n, rp, rs)`, a port of scipy `ellipap` in Orfanidis' formulation: the selectivity from the degree equation (`ellipdeg`, by its nome series), the zeros `I/(Sqrt[m] sn(j K/n, m))` from Jacobi elliptic functions (`sig_ellipj`, descending AGM then the backward phase recursion), and the poles from `sn`, `cn`, `dn` at `v0 = K r/(n K1)` with `r` from the inverse `sc` function (`arc_jac_sc1`, Landen's recursion). Complete integrals use the AGM (`sig_ellipk`). By order the ripple is 3.0103 dB and the stopband gain `1 - 1/Sqrt[2]`; the minimum-order forms use scipy `ellipord`, `n = Ceiling[K(k) K'(k1)/(K'(k) K(k1))]` from the selectivity and discrimination moduli.

**Data structures.** The prototype is a `SigZPK`: interleaved complex zero and pole arrays and a real gain, grown in place by the band transforms. The output keeps the factored form, which the C model reader in `lti.c` later roots factor by factor.

**Complexity / limits.** `O(n)` for the prototype and transforms, `O(n^2)` for conjugate pairing, at order `n` (1 to 120 for this family). Machine precision only; an invalid specification issues `::spec` through `mth_message` and stays unevaluated (a symbolic specification stays unevaluated silently). The result is analog: `ToDiscreteTimeModel` and `ToSecondOrderSections` make it digital.

**Attributes:** `Protected`.

## References

- S. J. Orfanidis, *Lecture Notes on Elliptic Filter Design* (Rutgers University, 2006).
- T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987) (Butterworth, Chebyshev, elliptic and Bessel prototypes; order selection; frequency transformations).
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)

## Notes & additional examples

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
