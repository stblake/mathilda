### Worked examples

```mathematica
In[1]:= r = DimensionReduction[{{0, 0}, {1, 1}, {2, 2}, {3, 3}}, 1]  (* DimensionReduction returns a reusable reducer *)
In[2]:= r[{3, 3}]  (* apply it to one vector: its distance along the main direction from the mean {1.5, 1.5} *)
In[3]:= r[{{0, 0}, {1.5, 1.5}, {4, 4}}]  (* or to the rows of a matrix, including points that were not in the training data *)
In[4]:= {r["Method"], r["FeatureCount"], r["ReducedDimension"]}  (* properties *)
In[5]:= DimensionReduce[{{0, 0}, {1, 1}, {2, 2}, {3, 3}}, 1]  (* DimensionReduce instead returns the reduced training data *)
```

### Notes

A `DimensionReducerFunction` is produced by `DimensionReduction[data, k]`; it is not
written by hand. Applied to a vector of the original length it gives the `k` reduced
coordinates; applied to a matrix it reduces every row. It answers the properties
`"Method"`, `"FeatureCount"` and `"ReducedDimension"`.

- New data are centred on the means of the training data, so reductions of different batches can be compared.
- A vector of the wrong length, or an unknown property, leaves the expression unevaluated.
- The sign of each coordinate axis is a convention of the algorithm.
- See also `DimensionReduce`, `PrincipalComponents`.
