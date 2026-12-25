# BesselFilterModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BesselFilterModel[n]`**

designs an analog lowpass Bessel (maximally flat delay) filter of order n with a -3 dB cutoff of 1; BesselFilterModel\[{n, wc}\] puts the cutoff at wc; {"Lowpass" | "Highpass", n, wc} and {"Bandpass" | "Bandstop", n, {w1, w2}} give the band types; {"Lowpass", {wp, ws}, {ap, as}}, {"Highpass", {ws, wp}, {as, ap}}, {"Bandpass", {ws1, wp1, wp2, ws2}, {as, ap}} and {"Bandstop", {wp1, ws1, ws2, wp2}, {ap, as}} choose the least order meeting the attenuations (dB). A second argument names the variable. The result is a TransferFunctionModel.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The order-3 lowpass: c0/theta_3(w s), theta_n the reverse Bessel polynomial, expanded

```mathematica
In[1]:= BesselFilterModel[3, s]
Out[1]= TransferFunctionModel[{{{15.0}}, {{15.0 + 26.3351 s + 18.4943 s^2 + 5.41166 s^3}}}, s]
```

The cutoff moved to 2

```mathematica
In[2]:= BesselFilterModel[{3, 2.}, s]
Out[2]= TransferFunctionModel[{{{15.0}}, {{15.0 + 13.1675 s + 4.62358 s^2 + 0.676457 s^3}}}, s]
```

Magnitude normalised: -3 dB at the cutoff

```mathematica
In[3]:= Round[Abs[FrequencyResponse[BesselFilterModel[4, s], {0., 1., 3.}]], 0.0001]
Out[3]= {1.0, 0.7071, 0.0557}
```

A maximally flat group delay through the passband

```mathematica
In[4]:= GroupDelay[BesselFilterModel[5, s], {0., 0.5, 1.}]
Out[4]= {2.42741, 2.42739, 2.41776}
```

The poles of the normalised design

```mathematica
In[5]:= TransferFunctionPoles[BesselFilterModel[3, s]]
Out[5]= {{{-1.04741 + 0.999264*I, -1.04741 - 0.999264*I, -1.32268}}}
```

A highpass design, factored

```mathematica
In[6]:= BesselFilterModel[{"Highpass", 2, 1.}, s]
Out[6]= TransferFunctionModel[{{{1.0 s^2}}, {{0.618034 + 1.36165 s + s^2}}}, s]
```

A step, to compare overshoot

```mathematica
In[7]:= x = Table[UnitStep[k - 10], {k, 0, 39}];
```

A Bessel step response barely overshoots; a Butterworth one rings

```mathematica
In[8]:= Round[{Max[RecurrenceFilter[ToDiscreteTimeModel[BesselFilterModel[{4, 0.5}, s], 1, z], x]], Max[RecurrenceFilter[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.5}, s], 1, z], x]]}, 0.001]
Out[8]= {1.016, 1.116}
```

## Implementation notes

**Algorithm.** `design_head` parses the specification as for the other families (`parse_spec`). A lowpass by order is built directly by `sig_bessel_poly`: the reverse Bessel polynomial `theta_n` with integer coefficients `c_k = (2n - k)!/(2^(n-k) k! (n-k)!)` (by the ratio recurrence, rounded), its roots by `sig_poly_roots`, and the -3 dB frequency `w` of `c0/theta_n(s)` found by the secant method from 1.5 (scipy `_norm_factor`, `norm='mag'`). The model is `c0/Sum[c_k (w s/wc)^k]`, expanded. Highpass and band types go through `sig_besselap` (the roots of `theta_n` divided by `w`) and the `lp2*_zpk` transforms, and are written in factored form by `model_from_zpk`. The minimum-order specification forms have no Bessel order formula: `design_spec` declines and the call stays unevaluated with `::spec`.

**Data structures.** Coefficient array `c[0..n]` (`n <= 25`) and a `SigZPK` for the transformed types.

**Complexity / limits.** `O(n^3)` for the companion-matrix roots, a few dozen secant steps. Orders 1 to 25. The expanded lowpass is rooted by the companion matrix when its poles are asked for, unlike the factored designs; the magnitude normalisation differs from MATLAB `besself`, which normalises the delay.

**Attributes:** `Protected`.

## References

- W. E. Thomson, *Delay networks having maximally flat frequency characteristics*, Proc. IEE Part III **96** (1949) 487-490.
- T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987) (Butterworth, Chebyshev, elliptic and Bessel prototypes; order selection; frequency transformations).
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)

## Notes & additional examples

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
