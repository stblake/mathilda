# FrequencyResponseFit

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FrequencyResponseFit[{w, h}, {nb, na}]`**

gives the discrete-time TransferFunctionModel whose frequency response best fits h at the frequencies w (radians per sample) in the equation-error sense (invfreqz); SamplingPeriod -\> None fits a continuous-time model in s (invfreqs).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

17 frequencies from 0 to Nyquist

```mathematica
In[1]:= w = Range[0., Pi, Pi/16];
```

The frequency response of (1 + 0.5/z)/(1 - 0.6/z)

```mathematica
In[2]:= hw = (1 + 0.5 Exp[-I w])/(1 - 0.6 Exp[-I w]);
```

The fit recovers the model

```mathematica
In[3]:= FrequencyResponseFit[{w, hw}, {1, 1}] /. \[FormalZ] -> z
Out[3]= TransferFunctionModel[{{{0.5 + 1.0 z}}, -0.6 + 1.0 z}, z, SamplingPeriod -> 1]
```

Keep the fitted model

```mathematica
In[4]:= sys = FrequencyResponseFit[{w, hw}, {1, 1}];
```

Its pole and zero

```mathematica
In[5]:= Chop[{TransferFunctionPoles[sys], TransferFunctionZeros[sys]}]
Out[5]= {{{{0.6}}}, {{{-0.5}}}}
```

Its response matches the data

```mathematica
In[6]:= Round[Max[Abs[FrequencyResponse[sys, w] - hw]], 10.^-10]
Out[6]= 0.0
```

With a sampling period the frequencies are in radians per unit time

```mathematica
In[7]:= FrequencyResponseFit[{w/0.01, hw}, {1, 1}, SamplingPeriod -> 0.01] /. \[FormalZ] -> z
Out[7]= TransferFunctionModel[{{{0.5 + 1.0 z}}, -0.6 + 1.0 z}, z, SamplingPeriod -> 0.01]
```

Frequencies for a continuous-time fit

```mathematica
In[8]:= ws = Range[0.1, 10., 0.1];
```

With no sampling period the fit is a continuous-time model in s, here 2/(s + 1)

```mathematica
In[9]:= FrequencyResponseFit[{ws, 2/(I ws + 1)}, {0, 1}, SamplingPeriod -> None] /. \[FormalS] -> s
Out[9]= TransferFunctionModel[{{{2.0}}, 1.0 + 1.0 s}, s]
```

## Implementation notes

**Algorithm.** `builtin_frequency_response_fit` reads `SamplingPeriod` (default 1, a positive `tau`, or `None` for continuous time), the orders `{nb, na}`, a real frequency vector and a complex response vector of equal length (`sig_vector_real`, `sig_vector_cplx`). It builds the equation-error system of MATLAB's `invfreqz`/`invfreqs` with unit weights. Each frequency `f` gives a row `D[f]`: `h_f Exp[-I (j+1) w tau]` for the `na` denominator unknowns and `-Exp[-I j w tau]` for the `nb + 1` numerator ones, against the right side `-h_f`. In continuous time the exponentials are replaced by the powers `(I w)^(na-1-j)` and `(I w)^(nb-j)`, and the right side is `-h_f (I w)^na`. The real normal equations `R th = Vd` (`R = Re(D^H D)`, `Vd = Re(D^H v)`) are solved by `sig_solve_cplx`, Gaussian elimination with partial pivoting, deliberately as MATLAB's `R\Vd` does: the columns are powers of `w`, and a rank-revealing least-squares solve misjudges their scale. The solution splits into monic `a` and `b`. A discrete model is written by `zmodel` in positive powers of `\[FormalZ]` with the given `SamplingPeriod`. A continuous one is written in descending powers of `\[FormalS]`, with no `SamplingPeriod`.

**Data structures.** A dense complex `nw x (na + nb + 1)` design matrix and right side (interleaved doubles), the real `(na+nb+1)^2` normal matrix `R`, and its complex copy for the solver. The result is a `TransferFunctionModel` with machine-real coefficients.

**Complexity / limits.** `O(nw (na + nb)^2)` to form the normal equations and `O((na + nb)^3)` to solve them. The normal equations square the condition number, and continuous-time columns grow like `w^na`, so high orders over wide frequency ranges lose accuracy unless the frequencies are rescaled. Only the linear equation-error fit is provided: no weights, and no Gauss–Newton output-error refinement (MATLAB's `iter` argument). A singular system declines. Machine precision only. It answers a model, so it has no `Compile[]` lowering.

**Attributes:** `Protected`.

## References

- E. C. Levy, *Complex-curve fitting*, IRE Trans. Automatic Control **AC-4** (1959) 37-43.
- T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987).
- Source: [`src/signal/sysid.c`](https://github.com/stblake/mathilda/blob/main/src/signal/sysid.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_sysid.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_sysid.c)

## Notes & additional examples

### Notes

- `FrequencyResponseFit[{w, h}, {nb, na}]` fits `B/A` (orders `nb`, `na`, `A` monic) to complex response samples `h` at real frequencies `w`. With the default `SamplingPeriod -> 1`, or any `tau`, the model is discrete time in `\[FormalZ]`, `w` is in radians per unit time, and `w tau` is the normalised frequency. This is MATLAB's `invfreqz`. `SamplingPeriod -> None` fits a continuous-time model in `\[FormalS]`, as MATLAB `invfreqs` does.
- The fit is the linear equation-error method: it minimises `Sum[Abs[B(w_f) - h_f A(w_f)]^2]` with unit weights by solving the real normal equations with LU and partial pivoting, as MATLAB's `R\Vd` does. There is no iterative output-error refinement, so noisy data biases the poles.
- The continuous-time columns are powers of `I w`, so high orders over wide frequency ranges become ill-conditioned; rescale the frequencies first.
- The answer is a `TransferFunctionModel`, not an array, so the head is not lowered in `Compile[]`. Machine precision only.
