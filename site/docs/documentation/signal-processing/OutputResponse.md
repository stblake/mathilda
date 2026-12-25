# OutputResponse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`OutputResponse[sys, {u1, u2, ...}]`**

gives the output sequences of a discrete-time single-input system driven by the input sequence ui from rest.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The impulse response of 1/(z - 1/2): one sample of delay, then halving

```mathematica
In[1]:= OutputResponse[TransferFunctionModel[1/(z - 1/2), z, SamplingPeriod -> 1], {1, 0, 0, 0, 0}]
Out[1]= {{0.0, 1.0, 0.5, 0.25, 0.125}}
```

A step response, rising towards the DC gain 2

```mathematica
In[2]:= OutputResponse[TransferFunctionModel[z/(z - 1/2), z, SamplingPeriod -> 1], {1, 1, 1, 1, 1}]
Out[2]= {{1.0, 1.5, 1.75, 1.875, 1.9375}}
```

A state-space model, started from rest

```mathematica
In[3]:= OutputResponse[StateSpaceModel[{{{1/2}}, {{1}}, {{1}}, {{0}}}, SamplingPeriod -> 1], {1, 0, 0, 0}]
Out[3]= {{0.0, 1.0, 0.5, 0.25}}
```

A packed delayed step

```mathematica
In[4]:= u = N[UnitStep[Range[0, 9] - 1]];
```

A packed input is filtered on its buffer

```mathematica
In[5]:= OutputResponse[TransferFunctionModel[0.5/(z - 0.5), z, SamplingPeriod -> 1], u]
Out[5]= {{0.0, 0.0, 0.5, 0.75, 0.875, 0.9375, 0.96875, 0.984375, 0.992188, 0.996094}}
```

A complex input sequence

```mathematica
In[6]:= OutputResponse[TransferFunctionModel[z/(z - 0.5), z, SamplingPeriod -> 1], {1, I, 0}]
Out[6]= {{1.0, 0.5 + 1.0*I, 0.25 + 0.5*I}}
```

A notch design and a short signal

```mathematica
In[7]:= m = NotchFilterModel[{0.5, 5}, z]; x = N[Table[Sin[0.5 k] + Sin[0.05 k], {k, 0, 9}]];
```

The same recursion RecurrenceFilter runs on a model

```mathematica
In[8]:= First[OutputResponse[m, x]] == RecurrenceFilter[m, x]
Out[8]= True
```

With the model a literal, the call compiles

```mathematica
In[9]:= Compile[{{u, _Real, 1}}, OutputResponse[TransferFunctionModel[0.5/(z - 0.5), z, SamplingPeriod -> 1], u]][{1., 1., 1., 1.}]
Out[9]= {{0.0, 0.5, 0.75, 0.875}}
```

## Implementation notes

**Algorithm.** `builtin_output_response` asks `sig_lti_filter_pair` for the model as a `RecurrenceFilter` coefficient pair: the machine coefficients from `lti_coef` (the C factor reader, else the package's ``SignalLTI`Coefficients``), descending powers of `z` left-padded to one length so they read as powers of `z^-1`. A continuous-time model or an improper one (a leading zero in the padded denominator) declines. The input is ingested with `sig_buf_ingest(..., SIG_RANK1 | SIG_COMPLEX)`, and `sig_lfilter_init` / `sig_lfilter_run` run the transposed direct form II recursion of `src/signal/sig_iir.c` from a zero state, with scipy `lfilter`'s order of operations, so results match it bit for bit.

**Data structures.** The input is a borrowed `double` buffer (packed list or `NDArray`, interleaved for complex data); the state vector has `max(nb, na) - 1` entries. The output is emitted with `sig_emit` as a packed `1 x n` matrix `{{y..}}`, one row per output. The head is on the `AWARE` list in `src/pack.c`, and `Compile[]` lowers it through the `ka` row in `src/signal/signal_compile_rows.h` (dtype class `'W'`).

**Complexity / limits.** `O(n m)` for `n` samples and model order `m`. Machine precision; complex inputs are filtered in complex arithmetic. Symbolic, MIMO and continuous-time models leave the call unevaluated (discretise first). The result is a plain packed matrix even for an `NDArray` input.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 6 (the transposed direct form II structure).
- Source: [`src/signal/lti.c`](https://github.com/stblake/mathilda/blob/main/src/signal/lti.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_lti.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_lti.c)

## Notes & additional examples

### Notes

- `OutputResponse[sys, u]` drives a single-input discrete-time model from zero
  initial state with the sequence `u` and returns `{{y1, y2, ...}}` (one row
  per output). The `k`-th output depends on inputs up to `k`, so a strictly
  proper model starts with a zero.
- The model's numerator and denominator (descending powers of `z`) are padded
  to one length and run through the direct-form-II-transposed recursion of
  `RecurrenceFilter` (scipy `lfilter`), in machine arithmetic.
- Continuous-time, symbolic and MIMO models leave the call unevaluated:
  discretise first with `ToDiscreteTimeModel`.
- scipy counterpart: `dlsim` (and `dlti.output`); MATLAB `lsim` on a
  discrete-time model.
