### Worked examples

```mathematica
In[1]:= p = Predict[{1 -> 2, 2 -> 4, 3 -> 6}]  (* fit a predictor; it prints without its parameters *)
In[2]:= p[10]  (* apply it to a new input *)
In[3]:= p[{10, 20}]  (* or to several inputs at once *)
In[4]:= p["Coefficients"]  (* the intercept and the slope *)
In[5]:= p["Properties"]  (* the properties it answers *)
In[6]:= q = Predict[{{1, 1} -> 3, {2, 1} -> 4, {1, 2} -> 5, {3, 3} -> 9}]; q[{2, 2}]  (* two features: the data follow x + 2 y *)
In[7]:= n = Predict[{1 -> 1, 2 -> 4, 3 -> 9, 10 -> 100}, Method -> "NearestNeighbors"]; {n[2.2], n["NeighborCount"]}  (* the average of the three nearest training values *)
```

### Notes

A `PredictorFunction` is produced by `Predict`; it is not written by hand. Apply it to a
feature vector, or to a plain number when there is one feature, to get a prediction; a
list of examples gives a list of predictions.

| Property | Value |
|---|---|
| `"Method"` | `"LinearRegression"` or `"NearestNeighbors"` |
| `"Coefficients"` | for linear regression `{intercept, w1, w2, ...}`; for nearest neighbours the stored training rows |
| `"FeatureCount"` | the number of features |
| `"NeighborCount"`, `"TrainingData"` | nearest neighbours only |
| `"Properties"` | the list of available properties |

- An unknown property, or a vector of the wrong length, leaves the expression unevaluated.
- `LinearModelFit` returns a `FittedModel`, which also gives the fitted formula.
- See also `Predict`, `ClassifierFunction`.
