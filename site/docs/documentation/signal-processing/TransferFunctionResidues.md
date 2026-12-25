# TransferFunctionResidues

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TransferFunctionResidues[sys]`**

gives {r, p, k}, the partial-fraction expansion of a single-input single-output model: residues r, poles p (repeated poles adjacent, in increasing powers) and the direct polynomial k (residue; residuez for a discrete model, in powers of 1/(1 - p z^-1)). TransferFunctionModel\[{"Residues", r, p, k}, s\] inverts it.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The result is {residues, poles, direct term}: 1/(s + 1) + 2/(s + 2)

```mathematica
In[1]:= TransferFunctionResidues[TransferFunctionModel[(4 + 3 s)/(2 + 3 s + s^2), s]]
Out[1]= {{1.0, 2.0}, {-1.0, -2.0}, {}}
```

A non-strictly-proper model has a direct polynomial term

```mathematica
In[2]:= TransferFunctionResidues[TransferFunctionModel[(s^2 + 1)/(s^2 + 3 s + 2), s]]
Out[2]= {{2.0, -5.0}, {-1.0, -2.0}, {1.0}}
```

A repeated pole is listed once per power, in increasing powers

```mathematica
In[3]:= TransferFunctionResidues[TransferFunctionModel[1/((s + 1)^2 (s + 2)), s]]
Out[3]= {{-1.0, 1.0, 1.0}, {-1.0, -1.0, -2.0}, {}}
```

Complex poles give complex residues

```mathematica
In[4]:= TransferFunctionResidues[TransferFunctionModel[1/(s^2 + 1), s]]
Out[4]= {{0.0 - 0.5*I, 0.0 + 0.5*I}, {0.0 + 1.0*I, 0.0 - 1.0*I}, {}}
```

A discrete model expands in 1/(1 - p z^-1), with the direct term in powers of z^-1, as scipy residuez

```mathematica
In[5]:= TransferFunctionResidues[TransferFunctionModel[(z^2 + 1)/(z^2 - 0.75 z + 0.125), z, SamplingPeriod -> 1]]
Out[5]= {{-17.0, 10.0}, {0.25, 0.5}, {8.0}}
```

An expansion back to a model, as scipy invresz

```mathematica
In[6]:= TransferFunctionModel[{"Residues", {-1., 2.}, {0.25, 0.5}, {}}, z, SamplingPeriod -> 1]
Out[6]= TransferFunctionModel[{{{z^2}}, 0.125 - 0.75 z + z^2}, z, SamplingPeriod -> 1]
```

The expansion of a discrete model

```mathematica
In[7]:= r = TransferFunctionResidues[TransferFunctionModel[z^2/(z^2 - 0.75 z + 0.125), z, SamplingPeriod -> 1]];
```

The residues give the impulse response h[n] = Sum r p^n in closed form

```mathematica
In[8]:= {Table[Total[r[[1]] r[[2]]^n], {n, 0, 4}], First[OutputResponse[TransferFunctionModel[z^2/(z^2 - 0.75 z + 0.125), z, SamplingPeriod -> 1], {1, 0, 0, 0, 0}]]}
Out[8]= {{1.0, 0.75, 0.4375, 0.234375, 0.121094}, {1.0, 0.75, 0.4375, 0.234375, 0.121094}}
```

A state-space model, through its transfer function

```mathematica
In[9]:= TransferFunctionResidues[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}]]
Out[9]= {{1.0, -1.0}, {-1.0, -2.0}, {}}
```

## Implementation notes

**Algorithm.** `builtin_transfer_function_residues` takes the model's real coefficients from `sig_lti_coefficients` (the C factor reader or the package). A discrete model is rewritten in powers of `z^-1` (both lists left-padded to one length, trailing zeros trimmed, coefficients reversed), as scipy `residuez`; a continuous one has leading zero numerator coefficients stripped, as `residue`. The poles are the denominator's roots (`real_roots`: `sig_poly_roots` reordered so the positive-imaginary member of a pair comes first, as `numpy.roots`). A non-proper numerator is divided first (`cp_div`, a port of numpy `polydiv` that strips remainder leading terms within `10^-8` of zero) to give the direct term `k`. `unique_roots` merges poles within `10^-3` (averaging them) and counts multiplicities, `sort_poles` orders them by magnitude (stable insertion sort), and `compute_residues` follows scipy `_compute_residues`: for a simple pole `num(p)/factor(p)` with `factor` the product of the other poles' factors (`compute_factors`, by suffix products), for a pole of multiplicity `m` `m` residues by successive division of the numerator by `(v - p)`. A discrete model's residues are computed at the inverted poles and scaled by `(-p)^power / a_rev[0]`.

**Data structures.** Polynomials are descending complex `CPoly` arrays (`Cx` pairs); poles with multiplicities are `PoleM` records. The three results are emitted by `sig_emit_vec`, packed real vectors when all imaginary parts are zero and packed complex vectors otherwise; `k` is `{}` for a strictly proper model.

**Complexity / limits.** `O(d^3)` for the roots and `O(d^2)` per residue for degree `d`. Machine precision (exact models are numericalised); clustered poles closer than `10^-3` are treated as one repeated pole by design, as in scipy. Symbolic and MIMO models leave the call unevaluated. `TransferFunctionModel[{"Residues", r, p, k}, v]` inverts the result.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 3 (inverse z-transform by partial-fraction expansion).
- A. Edelman and H. Murakami, *Polynomial roots from companion matrix eigenvalues*, Math. Comp. **64** (1995) 763-776.
- Source: [`src/signal/sysid.c`](https://github.com/stblake/mathilda/blob/main/src/signal/sysid.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_sysid.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_sysid.c)

## Notes & additional examples

### Notes

- `TransferFunctionResidues[sys]` gives `{r, p, k}` for a SISO model:
  continuous time `H(s) = Sum r_i/(s - p_i)^m_i + k(s)` with `k` in descending
  powers of `s` (scipy `residue`); discrete time
  `H(z) = Sum r_i/(1 - p_i z^-1)^m_i + k(z^-1)` with `k` in increasing powers
  of `z^-1` (scipy `residuez`).
- Poles are sorted by magnitude. Poles within `10^-3` of each other count as
  one repeated pole (averaged), and a pole of multiplicity `m` contributes `m`
  residues, in increasing powers of its factor.
- A port of scipy's residue algorithm (polynomial division for `k`,
  `unique_roots`, the factor products of `_compute_factors`, and successive
  division at a repeated pole), in machine complex arithmetic; exact models are
  converted to machine numbers. A symbolic model leaves the call unevaluated.
- `TransferFunctionModel[{"Residues", r, p, k}, v(, SamplingPeriod -> tau)]`
  inverts it (scipy `invres` / `invresz`). MATLAB counterparts: `residue`,
  `residuez`.
