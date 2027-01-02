---
source: src/ml/predict.c
---
**Definition.** `PredictorFunction[method, parameters, featureCount, extra]` is the fitted object that `Predict` returns. The head is inert: it has only a docstring and the attribute `Protected`. Applying it to arguments is handled by `ml_model_apply`, which the evaluator calls when the head of an expression is a fitted model.

**Representation.** `ml_make_model` builds the four arguments. For `"LinearRegression"` the parameters are the coefficients `{intercept, w1, ...}` found by least squares (`ml_ols`). For `"NearestNeighbors"` they are the training rows with the response appended to each, and the last argument is the number of neighbours (3 unless `"NeighborsNumber"` was given, and never more than the number of examples). The printer hides everything after the method name; `FullForm` shows it.

**Application.** `ml_model_apply` checks the shape of the object, since it could have been typed by hand. A list of examples is handled by `ml_apply_batch`, a string as a property, and a feature vector by the method: a dot product with the coefficients, or the average response of the nearest training rows in Euclidean distance.

**Complexity / limits.** A linear prediction costs one operation for each feature; a nearest-neighbour prediction reads the whole training set. Results are machine numbers.
