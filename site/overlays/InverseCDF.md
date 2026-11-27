### Worked examples

```mathematica
In[1]:= InverseCDF[NormalDistribution[], 0.975]  (* the two-sided 95% critical value *)
```

```mathematica
In[1]:= InverseCDF[NormalDistribution[], 0.975`25]  (* arbitrary precision is kept *)
```

```mathematica
In[1]:= InverseCDF[NormalDistribution[m, s], 0.3]  (* symbolic parameters, numeric probability *)
```

```mathematica
In[1]:= InverseCDF[UniformDistribution[{2, 6}], {0, 1/2, 1}]  (* threads over a list of probabilities *)
```

```mathematica
In[1]:= {InverseCDF[ExponentialDistribution[l], 1/2], InverseCDF[ExponentialDistribution[1], 1]}  (* the exponential median, and Infinity at q = 1 *)
```

```mathematica
In[1]:= CDF[NormalDistribution[], InverseCDF[NormalDistribution[], 0.3]]  (* a round trip through CDF *)
```

```mathematica
In[1]:= k = SmoothKernelDistribution[{1., 2., 2.5, 4.}];  (* a kernel density estimate *)
```

```mathematica
In[1]:= Round[CDF[k, InverseCDF[k, 0.25]], 0.0001]  (* the kernel quantile is found by bisection *)
```

### Notes

- For these continuous univariate distributions `InverseCDF[d, q]` equals `Quantile[d, q]`.
- The probability `q` must be a number in `[0, 1]`. A symbolic `q`, or one outside that
  range such as `1.5`, leaves the call unevaluated.
- Supported: `NormalDistribution`, `UniformDistribution[{a, b}]`,
  `ExponentialDistribution`, and a univariate `SmoothKernelDistribution`.
- Attributes: `Protected`. See also: `CDF`, `Quantile`, `InverseErfc`.
