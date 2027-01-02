### Worked examples

```mathematica
In[1]:= d = LearnDistribution[{1.0, 2.0, 3.0, 4.0, 5.0}]  (* a normal distribution fitted to numbers; it prints without its parameters *)
In[2]:= FullForm[d]  (* FullForm shows them: the mean 3 and the variance 2.5 *)
In[3]:= PDF[d, {3.0}]  (* the density; the point is a vector with one entry for each dimension *)
In[4]:= PDF[NormalDistribution[3, Sqrt[2.5]], 3.]  (* the same value from the distribution written out *)
In[5]:= e = LearnDistribution[{"red", "red", "blue", "red"}]; PDF[e, "red"]  (* for data that are not numbers the relative frequencies are learned *)
In[6]:= k = SmoothKernelDistribution[{1., 2., 2.5, 4.}]  (* a kernel density estimate is returned as the same kind of object *)
In[7]:= Table[PDF[k, {x}], {x, 0., 5., 1.}]  (* the smoothed density at a few points *)
In[8]:= SeedRandom[1]; Length[RandomVariate[d, 100]]  (* random samples can be drawn from a fitted distribution *)
```

### Notes

A `LearnedDistribution` is produced by `LearnDistribution` or
`SmoothKernelDistribution`; it is not written by hand. It prints as
`LearnedDistribution["method", <>]`.

| Method name | Fitted model |
|---|---|
| `"Multinormal"` | one normal distribution with a mean vector and a covariance matrix |
| `"GaussianMixture"` | a weighted sum of normal distributions |
| `"SmoothKernel"` | a kernel density estimate |
| `"ContingencyTable"` | a probability for each distinct outcome |

`PDF[dist, x]` takes a vector `x` with one entry for each dimension; in one dimension a
plain number is also accepted. See also `LearnDistribution`, `SmoothKernelDistribution`,
`RandomVariate`.
