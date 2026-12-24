### Worked examples

```mathematica
In[1]:= TransferFunctionResidues[TransferFunctionModel[(4 + 3 s)/(2 + 3 s + s^2), s]]  (* the result is {residues, poles, direct term}: 1/(s + 1) + 2/(s + 2) *)
```

```mathematica
In[1]:= TransferFunctionResidues[TransferFunctionModel[(s^2 + 1)/(s^2 + 3 s + 2), s]]  (* a non-strictly-proper model has a direct polynomial term *)
```

```mathematica
In[1]:= TransferFunctionResidues[TransferFunctionModel[1/((s + 1)^2 (s + 2)), s]]  (* a repeated pole is listed once per power, in increasing powers *)
```

```mathematica
In[1]:= TransferFunctionResidues[TransferFunctionModel[1/(s^2 + 1), s]]  (* complex poles give complex residues *)
```

```mathematica
In[1]:= TransferFunctionResidues[TransferFunctionModel[(z^2 + 1)/(z^2 - 0.75 z + 0.125), z, SamplingPeriod -> 1]]  (* a discrete model expands in 1/(1 - p z^-1), with the direct term in powers of z^-1, as scipy residuez *)
```

```mathematica
In[1]:= TransferFunctionModel[{"Residues", {-1., 2.}, {0.25, 0.5}, {}}, z, SamplingPeriod -> 1]  (* an expansion back to a model, as scipy invresz *)
```

```mathematica
In[1]:= r = TransferFunctionResidues[TransferFunctionModel[z^2/(z^2 - 0.75 z + 0.125), z, SamplingPeriod -> 1]];  (* the expansion of a discrete model *)
```

```mathematica
In[1]:= {Table[Total[r[[1]] r[[2]]^n], {n, 0, 4}], First[OutputResponse[TransferFunctionModel[z^2/(z^2 - 0.75 z + 0.125), z, SamplingPeriod -> 1], {1, 0, 0, 0, 0}]]}  (* the residues give the impulse response h[n] = Sum r p^n in closed form *)
```

```mathematica
In[1]:= TransferFunctionResidues[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}]]  (* a state-space model, through its transfer function *)
```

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
