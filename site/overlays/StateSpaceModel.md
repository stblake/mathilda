### Worked examples

```mathematica
In[1]:= StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}]  (* the feedthrough matrix d defaults to zeros *)
```

```mathematica
In[1]:= StateSpaceModel[TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]]  (* the controllable canonical realisation of a transfer function *)
```

```mathematica
In[1]:= StateSpaceModel[TransferFunctionModel[(s^2 + 1)/(s^2 + 3 s + 1), s]]  (* a proper but not strictly proper model gets a nonzero d *)
```

```mathematica
In[1]:= ss = StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}];  (* a model to reuse below *)
```

```mathematica
In[1]:= ss[s]  (* applying the model gives c (s I - a)^-1 b + d *)
```

```mathematica
In[1]:= TransferFunctionPoles[ss]  (* the poles are the eigenvalues of a *)
```

```mathematica
In[1]:= StateSpaceModel[{{{-a}}, {{1}}, {{1}}}]  (* symbolic entries are allowed *)
```

```mathematica
In[1]:= ToDiscreteTimeModel[ss, 0.1, Method -> "ZeroOrderHold"]  (* a hold discretisation stays in state space *)
```

```mathematica
In[1]:= OutputResponse[StateSpaceModel[{{{1/2}}, {{1}}, {{1}}, {{0}}}, SamplingPeriod -> 1], {1, 0, 0, 0}]  (* a discrete-time state-space model driven by a unit impulse *)
```

### Notes

- `StateSpaceModel[{a, b, c, d}]` is `x' = a.x + b.u`, `y = c.x + d.u`; with
  `SamplingPeriod -> tau` it is `x[k+1] = a.x[k] + b.u[k]`. Matrices are given
  as lists of rows, so a column `b` is `{{0}, {1}}`.
- `StateSpaceModel[tfm]` realises a SISO transfer function in controllable
  canonical (companion) form, normalised by the leading denominator
  coefficient; an improper model stays unevaluated.
- `TransferFunctionModel[ssm]`, `ssm[x]`, the poles and zeros, and the
  bilinear and rectangular discretisations go through the transfer function
  `c (v I - a)^-1 b + d`. `"ZeroOrderHold"`, `"FirstOrderHold"` and
  `"ImpulseInvariant"` act on the matrices directly and return a
  `StateSpaceModel`.
- scipy counterparts: `StateSpace`, `tf2ss`, `ss2tf`, `cont2discrete`; MATLAB
  `ss`.
