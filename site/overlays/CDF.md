### Worked examples

```mathematica
In[1]:= CDF[NormalDistribution[], 0]  (* exact input gives an exact value *)
```

```mathematica
In[1]:= CDF[NormalDistribution[m, s], x]  (* a symbolic point gives the formula *)
```

```mathematica
In[1]:= CDF[NormalDistribution[], N[Range[-2, 2]]]  (* threads over a list of machine points *)
```

```mathematica
In[1]:= {CDF[UniformDistribution[{0, 4}], x], CDF[UniformDistribution[{0, 4}], {-1, 1, 2, 5}]}  (* the uniform ramp, clamped to 0 and 1 *)
```

```mathematica
In[1]:= {CDF[ExponentialDistribution[2], 1], CDF[ExponentialDistribution[2.], 1]}  (* exact and machine rates *)
```

```mathematica
In[1]:= CDF[NormalDistribution[], 1.96`30]  (* arbitrary-precision input keeps its precision *)
```

```mathematica
In[1]:= CDF[NormalDistribution[]][0.5]  (* the operator form *)
```

```mathematica
In[1]:= CDF[UniformDistribution[{{0, 1}, {0, 2}}], {1/2, 1}]  (* the uniform distribution on a box *)
```

### Notes

- Supported: `NormalDistribution`, `UniformDistribution` (an interval or a box),
  `ExponentialDistribution`, and a univariate `SmoothKernelDistribution` (machine numbers).
- Invalid numeric parameters, such as a non-positive standard deviation or rate, raise
  `::posprm` and leave the call unevaluated.
- `InverseCDF` inverts it: `CDF[d, InverseCDF[d, q]]` gives back `q`.
- Attributes: `Protected`. See also: `PDF`, `InverseCDF`, `Quantile`.
