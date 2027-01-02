# LearnedDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LearnedDistribution[method, parameters, dimension, extra]`**

is the fitted distribution LearnDistribution returns. Use it with PDF. Unlike a SPECIFIED distribution such as NormalDistribution\[mu, sigma\], it prints elided, because its parameters are derived rather than user-supplied.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A normal distribution fitted to numbers; it prints without its parameters

```mathematica
In[1]:= d = LearnDistribution[{1.0, 2.0, 3.0, 4.0, 5.0}]
Out[1]= LearnedDistribution["Multinormal", <>]
```

FullForm shows them: the mean 3 and the variance 2.5

```mathematica
In[2]:= FullForm[d]
Out[2]= LearnedDistribution["Multinormal", List[List[3.0], List[2.5]], 1, 0]
```

The density; the point is a vector with one entry for each dimension

```mathematica
In[3]:= PDF[d, {3.0}]
Out[3]= 0.252313
```

The same value from the distribution written out

```mathematica
In[4]:= PDF[NormalDistribution[3, Sqrt[2.5]], 3.]
Out[4]= 0.252313
```

For data that are not numbers the relative frequencies are learned

```mathematica
In[5]:= e = LearnDistribution[{"red", "red", "blue", "red"}]; PDF[e, "red"]
Out[5]= 0.75
```

A kernel density estimate is returned as the same kind of object

```mathematica
In[6]:= k = SmoothKernelDistribution[{1., 2., 2.5, 4.}]
Out[6]= LearnedDistribution["SmoothKernel", <>]
```

The smoothed density at a few points

```mathematica
In[7]:= Table[PDF[k, {x}], {x, 0., 5., 1.}]
Out[7]= {0.0786247, 0.193543, 0.261314, 0.222411, 0.146687, 0.0661269}
```

Random samples can be drawn from a fitted distribution

```mathematica
In[8]:= SeedRandom[1]; Length[RandomVariate[d, 100]]
Out[8]= 100
```

## Implementation notes

**Definition.** `LearnedDistribution[method, parameters, dimension, extra]` is the
fitted distribution object that `LearnDistribution` and `SmoothKernelDistribution`
return. Use it with `PDF`. Unlike a *specified* distribution such as
`NormalDistribution[mu, sigma]`, it prints **elided** —
`LearnedDistribution["method", <>]` — because its parameters are derived rather than
user-supplied. It is `Protected`, has no builtin of its own, and its docstring is in
`dist.c`.

**Representation.** A four-slot inert head: a method-tag string (`"Multinormal"`,
`"SmoothKernel"`, `"GaussianMixture"`, `"ContingencyTable"`), the fitted `parameters` (mean and covariance
rows; or kernel bandwidths and sample rows; or mixture weights and components — a
positional layout that differs per method), the data `dimension`, and an `extra`
count (number of kernel samples or mixture components). `ml_read_learned`
(`src/ml/dist.c`) reads whichever shape the method tag names into an `MlDist` record;
`PDF` then evaluates the density in **log space** — log-sum-exp across mixture
components, a Cholesky Mahalanobis form for the multinormal — so a point several
standard deviations out does not underflow to a flat zero.

**Usage & limits.** Produced by fitting, not written by hand; pass it to `PDF[dist,
x]`, where `x` is a length-`dimension` vector — and for a 1-D fit a plain number
is accepted as well. The elided print hides the derived parameters by design;
`FullForm` still shows them.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist.c)
- Specification: [`docs/spec/builtins/machine-learning.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/machine-learning.md)
- Tests: [`tests/test_ml_dist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist.c)

## Notes & additional examples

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
