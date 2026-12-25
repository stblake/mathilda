# SecondOrderSections

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SecondOrderSections[m, SamplingPeriod -> tau]`**

represents the cascade of the biquads in the rows {b0, b1, b2, a0, a1, a2} of m. RecurrenceFilter, ZeroPhaseFilter, FrequencyResponse, GroupDelay and TransferFunctionModel accept it.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

An inert container: one biquad (z^2 + 2 z + 1)/(z^2 - 0.5 z + 0.25)

```mathematica
In[1]:= SecondOrderSections[{{1., 2., 1., 1., -0.5, 0.25}}, SamplingPeriod -> 1]
Out[1]= SecondOrderSections[{{1.0, 2.0, 1.0, 1.0, -0.5, 0.25}}, SamplingPeriod -> 1]
```

Filtering through the cascade, as scipy sosfilt

```mathematica
In[2]:= RecurrenceFilter[SecondOrderSections[{{1., 0., 0., 1., -0.5, 0.}}, SamplingPeriod -> 1], {1, 0, 0, 0}]
Out[2]= {1.0, 0.5, 0.25, 0.125}
```

The response is the product of the sections' responses

```mathematica
In[3]:= FrequencyResponse[SecondOrderSections[{{1., 2., 1., 1., 0., 0.}}, SamplingPeriod -> 1], {0., 1.}]
Out[3]= {4.0, 1.66446 - 2.59224*I}
```

A design converted to two sections

```mathematica
In[4]:= sos = ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.6}, s], 1, z, Method -> {"BilinearTransform", "CriticalFrequency" -> 0.6}]]
Out[4]= SecondOrderSections[{{0.00412163, 0.00824325, 0.00412163, 1.0, -1.08478, 0.314353}, {1.0, 2.0, 1.0, 1.0, -1.35737, 0.64463}}, SamplingPeriod -> 1]
```

A slow tone plus a fast one

```mathematica
In[5]:= x = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 63}];
```

Zero-phase filtering through the sections, as scipy sosfiltfilt

```mathematica
In[6]:= Round[Take[ZeroPhaseFilter[sos, x], {30, 34}] - Take[Table[Sin[0.2 k], {k, 0, 63}], {30, 34}], 0.001]
Out[6]= {0.0, 0.0, 0.0, 0.0, 0.0}
```

The group delay, section by section

```mathematica
In[7]:= Round[GroupDelay[sos, {0., 0.3, 0.6}], 0.0001]
Out[7]= {4.2238, 4.8923, 6.5449}
```

The cascade as one transfer function, still factored

```mathematica
In[8]:= TransferFunctionModel[sos] /. \[FormalZ] -> z
Out[8]= TransferFunctionModel[{{{(0.00412163 + 0.00824325 z + 0.00412163 z^2) (1.0 + 2.0 z + 1.0 z^2)}}, (0.64463 - 1.35737 z + 1.0 z^2) (0.314353 - 1.08478 z + 1.0 z^2)}, z, SamplingPeriod -> 1]
```

## Implementation notes

**Algorithm.** `SecondOrderSections` is registered with no builtin (`symtab_add_builtin("SecondOrderSections", NULL)`): it is an inert container recognised by `sig_is_sos`. Consumers parse it with `sig_sos_parse`, which ingests the matrix through `sig_buf_ingest(..., SIG_RANK2 | SIG_NONEMPTY)`, requires 6 columns and a nonzero `a0` in every row, divides rows with `a0 != 1`, and reads `SamplingPeriod`. `RecurrenceFilter[sos, x]` runs `sig_sos_recurrence` (scipy `sosfilt`: `sig_sosfilt`, each biquad in transposed direct form II from zero state, groups of sections interleaved sample-major with every state and coefficient in a local, bit-identical to the one-sample-through-all-sections loop); `ZeroPhaseFilter[sos, x]` runs `sig_sos_zero_phase` (scipy `sosfiltfilt`: odd, even or constant extension of `3 (2 nsec + 1 - min(#(b2 = 0), #(a2 = 0)))` samples by default, steady-state initial conditions from `sig_sosfilt_zi`, the backward pass in place with a negative stride). `FrequencyResponse` and `GroupDelay` evaluate section by section; `TransferFunctionModel[sos]` multiplies the quadratics (`sig_sos_to_tf`). Data of rank 2 is filtered per column, and complex data as its real and imaginary parts.

**Data structures.** An `nsec x 6` row-major `double` matrix (packed); filter state is `2 nsec` doubles per line.

**Complexity / limits.** `O(n nsec)` per filtered line, `O(nfreq nsec)` for a frequency response. Machine reals only (a malformed matrix makes the consumer decline). A cascade of biquads keeps the roots of a high-order design well conditioned where the expanded polynomials lose digits, which is why the design workflow ends here.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 6 (cascade form and the transposed direct form II biquad).
- Source: [`src/signal/sos.c`](https://github.com/stblake/mathilda/blob/main/src/signal/sos.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_iirdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_iirdesign.c)

## Notes & additional examples

### Notes

- `SecondOrderSections[m, SamplingPeriod -> tau]` holds scipy's `sos` array:
  an `n x 6` matrix with rows `{b0, b1, b2, a0, a1, a2}`, the cascade
  `Product[(b0 z^2 + b1 z + b2)/(a0 z^2 + a1 z + a2)]`. A row with `a0 != 1` is
  normalised when read; a first-order section has `b2 = a2 = 0`.
- It has no evaluation rules of its own. `RecurrenceFilter` (`sosfilt`),
  `ZeroPhaseFilter` (`sosfiltfilt`, with `Padding` and `PaddingSize`),
  `FrequencyResponse` and `GroupDelay` (`sosfreqz`, section by section) and
  `TransferFunctionModel` accept it; `ToSecondOrderSections` produces it.
- Coefficients are machine reals, read from a packed buffer; complex data is
  filtered as its real and imaginary parts. A cascade of biquads keeps a
  high-order design well conditioned where the expanded polynomials lose digits.
- MATLAB counterpart: the `sos` matrix of `sosfilt`, `zp2sos`, `tf2sos`.
