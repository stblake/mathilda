# CombFilterModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CombFilterModel[{w0, Q}]`**

gives the digital comb filter with notches at the multiples of w0 radians per sample (2 Pi/w0 an integer); CombFilterModel\[{"Peak", w0, Q}\] the peaking comb, with peaks at the odd multiples of w0/2 and zeros at the multiples of w0 (iircomb with pass\_zero=False).

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A notch comb of order 2 Pi/w0 = 8

```mathematica
In[1]:= CombFilterModel[{Pi/4, 10}, z]
Out[1]= TransferFunctionModel[{{{-0.863271 + 0.863271 z^8}}, {{-0.726543 + 1.0 z^8}}}, z, SamplingPeriod -> 1]
```

Notches at every multiple of w0, unit gain halfway between

```mathematica
In[2]:= Round[Abs[FrequencyResponse[CombFilterModel[{Pi/4, 10}, z], Pi/4 {0, 0.5, 1, 1.5, 2, 3}]], 0.0001]
Out[2]= {0.0, 1.0, 0.0, 1.0, 0.0, 0.0}
```

The 8 zeros are the 8th roots of unity

```mathematica
In[3]:= Sort[Round[Arg[First[First[TransferFunctionZeros[CombFilterModel[{Pi/4, 10}, z]]]]]/(Pi/4), 0.001]]
Out[3]= {-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0}
```

The peaking comb

```mathematica
In[4]:= CombFilterModel[{"Peak", Pi/4, 10}, z]
Out[4]= TransferFunctionModel[{{{-0.136729 + 0.136729 z^8}}, {{0.726543 + 1.0 z^8}}}, z, SamplingPeriod -> 1]
```

As scipy with pass_zero=False: peaks midway between the multiples of w0, zeros on them

```mathematica
In[5]:= Round[Abs[FrequencyResponse[CombFilterModel[{"Peak", Pi/4, 10}, z], Pi/4 {0, 0.5, 1, 1.5}]], 0.0001]
Out[5]= {0.0, 1.0, 0.0, 1.0}
```

Removing 50 Hz mains hum and all its harmonics at fs = 1000 Hz

```mathematica
In[6]:= CombFilterModel[{2 Pi 50/1000, 30}, z]
Out[6]= TransferFunctionModel[{{{-0.950202 + 0.950202 z^20}}, {{-0.900404 + 1.0 z^20}}}, z, SamplingPeriod -> 1]
```

## Implementation notes

**Algorithm.** `builtin_comb_filter_model` reads `{w0, Q}`, `{"Notch", w0, Q}` or `{"Peak", w0, Q}`, then requires `N = 2 Pi/w0` to be an integer within `10^-9` relative (`2 <= N <= 100000`), else `::frac`. It ports scipy `iircomb` with `pass_zero=False`: `(G0, G) = (1, 0)` for a notch, `(0, 1)` for a peak, `beta = tan(N (w0/Q)/4)`, `a = (1 - beta)/(1 + beta)`, `b = (G0 + G beta)/(1 + beta)`, `c = (G0 - G beta)/(1 + beta)`; the notch gets `{b, 0.., -c}` over `{1, 0.., -a}`, the peak `{b, 0.., c}` over `{1, 0.., a}`, in powers of `z^-1` up to `z^-N`. Both numerators vanish at the `N`-th roots of unity; the peak comb's poles, at `z^N = -a`, put its peaks at the odd multiples of `w0/2`. The two-term polynomials are built canonical and stamped by `zpoly_canon`, wrapped with `SamplingPeriod -> 1`.

**Data structures.** Two `N + 1` coefficient arrays (only the ends nonzero); the model has two terms per polynomial.

**Complexity / limits.** `O(N)` to scan the coefficient arrays, two terms emitted. Machine precision. Its zeros, when asked for, come from the degree-`N` companion matrix (`O(N^3)`).

**Attributes:** `Protected`.

## References

- S. J. Orfanidis, *Introduction to Signal Processing* (Prentice-Hall, 1996).
- Source: [`src/signal/iirdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/iirdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)

## Notes & additional examples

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
