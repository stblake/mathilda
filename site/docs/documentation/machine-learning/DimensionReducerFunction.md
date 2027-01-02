# DimensionReducerFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DimensionReducerFunction[method, {means, loadings...}, featureCount, reducedDimension]`**

is the reusable reducer DimensionReduction returns. Apply it to a feature vector, or to a matrix of them, to project into the reduced space.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

DimensionReduction returns a reusable reducer

```mathematica
In[1]:= r = DimensionReduction[{{0, 0}, {1, 1}, {2, 2}, {3, 3}}, 1]
Out[1]= DimensionReducerFunction["PrincipalComponentsAnalysis", <>]
```

Apply it to one vector: its distance along the main direction from the mean {1.5, 1.5}

```mathematica
In[2]:= r[{3, 3}]
Out[2]= {2.12132}
```

Or to the rows of a matrix, including points that were not in the training data

```mathematica
In[3]:= r[{{0, 0}, {1.5, 1.5}, {4, 4}}]
Out[3]= {{-2.12132}, {0.0}, {3.53553}}
```

Properties

```mathematica
In[4]:= {r["Method"], r["FeatureCount"], r["ReducedDimension"]}
Out[4]= {"PrincipalComponentsAnalysis", 2, 1}
```

DimensionReduce instead returns the reduced training data

```mathematica
In[5]:= DimensionReduce[{{0, 0}, {1, 1}, {2, 2}, {3, 3}}, 1]
Out[5]= {{-2.12132}, {-0.707107}, {0.707107}, {2.12132}}
```

## Implementation notes

**Definition.** `DimensionReducerFunction[method, {means, loadings...}, featureCount,
reducedDimension]` is the reusable projector that `DimensionReduction[data, k]` returns.
It is an **inert head** (no builtin, just a docstring and the `Protected` attribute),
produced by `DimensionReduction` and consumed by `predict.c` when applied.

**Representation.** A four-argument `EXPR_FUNCTION`: the `method`, a parameter block
holding the training-column `means` and the projection `loadings` (the retained
principal axes), the input `featureCount`, and `reducedDimension` — the target
dimension `k`. New rows are centred on the stored training means before projection,
which is what makes projections comparable across batches.

**Usage & limits.** `Protected`. Apply it to one feature vector, or to a matrix of
vectors, to project into the reduced space; it also answers `"Method"`,
`"FeatureCount"` and `"ReducedDimension"`. The difference from `DimensionReduce[data,
k]` — which returns the reduced *training* data — is that this object generalises to
data it was not trained on. It holds only the means and loadings, so it cannot
reconstruct the original rows.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/predict.c`](https://github.com/stblake/mathilda/blob/main/src/ml/predict.c)
- Specification: [`docs/spec/builtins/machine-learning.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/machine-learning.md)
- Tests: [`tests/test_ml_predict.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_predict.c)

## Notes & additional examples

### Notes

A `DimensionReducerFunction` is produced by `DimensionReduction[data, k]`; it is not
written by hand. Applied to a vector of the original length it gives the `k` reduced
coordinates; applied to a matrix it reduces every row. It answers the properties
`"Method"`, `"FeatureCount"` and `"ReducedDimension"`.

- New data are centred on the means of the training data, so reductions of different batches can be compared.
- A vector of the wrong length, or an unknown property, leaves the expression unevaluated.
- The sign of each coordinate axis is a convention of the algorithm.
- See also `DimensionReduce`, `PrincipalComponents`.
