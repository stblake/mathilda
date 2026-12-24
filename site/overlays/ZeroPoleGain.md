### Worked examples

```mathematica
In[1]:= ZeroPoleGain[TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]]  (* zeros, poles and gain of an exact model *)
```

```mathematica
In[1]:= ZeroPoleGain[TransferFunctionModel[(3 s^2 - 3)/(2 s^3 + 4 s + 1), s]]  (* the gain is the ratio of the leading coefficients; an irreducible cubic gives Root objects *)
```

```mathematica
In[1]:= ZeroPoleGain[TransferFunctionModel[(z + 1)^2/(z^2 - z/2 + 1/4), z, SamplingPeriod -> 1]]  (* a discrete-time model *)
```

```mathematica
In[1]:= ZeroPoleGain[ButterworthFilterModel[{3, 2.}, s]]  (* a machine design, read factor by factor *)
```

```mathematica
In[1]:= ZeroPoleGain[ToDiscreteTimeModel[ButterworthFilterModel[4, s], 0.5, z]]  (* the discretised design keeps its 4-fold zero exactly at -1 *)
```

```mathematica
In[1]:= ZeroPoleGain[TransferFunctionModel[{{{{-1}}}, {{{-2, -3}}}, {{4}}}, s, "ZeroPoleGain"]]  (* a zero-pole-gain model, sorted by the exact solver *)
```

```mathematica
In[1]:= ZeroPoleGain[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}]]  (* a state-space model, through its transfer function *)
```

### Notes

- `ZeroPoleGain[sys]` gives `{zeros, poles, k}` for a single-input
  single-output model, with `H(v) = k Product[v - z_i]/Product[v - p_j]`. A MIMO
  model stays unevaluated (use `TransferFunctionPoles` / `TransferFunctionZeros`).
- Exact and symbolic models: roots by `Solve`, `k` the exact ratio of leading
  coefficients. Machine models: roots factor by factor in C; a model already in
  `"ZeroPoleGain"` form returns its own lists unchanged.
- Corresponds to scipy `tf2zpk` (and `ss2zpk`), MATLAB `tf2zp` / `zpkdata`.
- `TransferFunctionModel[{{{z}}, {{p}}, {{k}}}, v, "ZeroPoleGain"]` builds a
  model from the result.
