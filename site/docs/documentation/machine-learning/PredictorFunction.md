# PredictorFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PredictorFunction[method, params, featureCount, extra]`**

is the fitted object Predict returns: method "LinearRegression" (params the coefficients, intercept first; extra 0) or "NearestNeighbors" (params the training rows; extra the neighbour count). Apply it to a feature vector to get a prediction, or to "Method", "Coefficients", "FeatureCount" or "Properties" to read it (NearestNeighbors also "NeighborCount" and "TrainingData"). A one-feature model also accepts a bare scalar.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Fit a predictor; it prints without its parameters

```mathematica
In[1]:= p = Predict[{1 -> 2, 2 -> 4, 3 -> 6}]
Out[1]= PredictorFunction["LinearRegression", <>]
```

Apply it to a new input

```mathematica
In[2]:= p[10]
Out[2]= 20.0
```

Or to several inputs at once

```mathematica
In[3]:= p[{10, 20}]
Out[3]= {20.0, 40.0}
```

The intercept and the slope

```mathematica
In[4]:= p["Coefficients"]
Out[4]= {0.0, 2.0}
```

The properties it answers

```mathematica
In[5]:= p["Properties"]
Out[5]= {"Coefficients", "FeatureCount", "Method", "Properties"}
```

Two features: the data follow x + 2 y

```mathematica
In[6]:= q = Predict[{{1, 1} -> 3, {2, 1} -> 4, {1, 2} -> 5, {3, 3} -> 9}]; q[{2, 2}]
Out[6]= 6.0
```

The average of the three nearest training values

```mathematica
In[7]:= n = Predict[{1 -> 1, 2 -> 4, 3 -> 9, 10 -> 100}, Method -> "NearestNeighbors"]; {n[2.2], n["NeighborCount"]}
Out[7]= {4.66667, 3}
```

## Implementation notes

**Definition.** `PredictorFunction[method, parameters, featureCount, extra]` is the fitted object that `Predict` returns. The head is inert: it has only a docstring and the attribute `Protected`. Applying it to arguments is handled by `ml_model_apply`, which the evaluator calls when the head of an expression is a fitted model.

**Representation.** `ml_make_model` builds the four arguments. For `"LinearRegression"` the parameters are the coefficients `{intercept, w1, ...}` found by least squares (`ml_ols`). For `"NearestNeighbors"` they are the training rows with the response appended to each, and the last argument is the number of neighbours (3 unless `"NeighborsNumber"` was given, and never more than the number of examples). The printer hides everything after the method name; `FullForm` shows it.

**Application.** `ml_model_apply` checks the shape of the object, since it could have been typed by hand. A list of examples is handled by `ml_apply_batch`, a string as a property, and a feature vector by the method: a dot product with the coefficients, or the average response of the nearest training rows in Euclidean distance.

**Complexity / limits.** A linear prediction costs one operation for each feature; a nearest-neighbour prediction reads the whole training set. Results are machine numbers.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/predict.c`](https://github.com/stblake/mathilda/blob/main/src/ml/predict.c)
- Specification: [`docs/spec/builtins/machine-learning.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/machine-learning.md)
- Tests: [`tests/test_ml_predict.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_predict.c)

## Notes & additional examples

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
