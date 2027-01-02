# ClassifierFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ClassifierFunction[method, parameters, featureCount, k]`**

is the fitted classifier Classify returns. Apply it to a feature vector to get a class, or to a feature vector and "Probabilities" to get one rule per class, "TopProbabilities" (or {"TopProbabilities", n}) for those of nonzero probability most likely first, or "Decision" for the class.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Classify returns a ClassifierFunction, printed without its data

```mathematica
In[1]:= c = Classify[{1 -> "low", 2 -> "low", 9 -> "high", 10 -> "high"}]
Out[1]= ClassifierFunction["NearestNeighbors", <>]
```

Apply it to a new point

```mathematica
In[2]:= c[1.5]
Out[2]= "low"
```

Or to several points at once

```mathematica
In[3]:= c[{1.5, 9.2}]
Out[3]= {"low", "high"}
```

One rule for each class

```mathematica
In[4]:= c[1.5, "Probabilities"]
Out[4]= {"low" -> 1.0, "high" -> 0.0}
```

Properties of the fitted classifier

```mathematica
In[5]:= {c["Method"], c["Classes"], c["FeatureCount"], c["NeighborCount"]}
Out[5]= {"NearestNeighbors", {"low", "high"}, 1, 1}
```

Two features and another method

```mathematica
In[6]:= m = Classify[{{0, 0} -> a, {1, 0} -> a, {5, 5} -> b, {6, 5} -> b}, Method -> "LogisticRegression"]; m[{1, 1}]
Out[6]= a
```

Classes of nonzero probability, most likely first

```mathematica
In[7]:= m[{1, 1}, "TopProbabilities"]
Out[7]= {a -> 0.99998, b -> 0.0000201934}
```

## Implementation notes

**Definition.** `ClassifierFunction[method, parameters, featureCount, k]` is the fitted
classifier object that `Classify` returns. It is an **inert head** (no builtin of its
own, just a docstring and the `Protected` attribute); it is produced by `Classify` and
consumed by the prediction machinery in `src/ml/predict.c` when you apply it.

**Representation.** A four-argument `EXPR_FUNCTION`: a `method` string (e.g.
`"NearestNeighbors"`, `"LogisticRegression"`, `"NaiveBayes"`), a `parameters` block
holding the fitted model (for nearest-neighbours this is the class-label list followed
by the labelled training rows), the integer `featureCount`, and `k`, the number of
classes. Because the object can also be typed by hand, `predict.c` treats its contents
as untrusted and validates them before use.

**Usage & limits.** `Protected`. Apply it to a feature vector to get the predicted
class; apply it to a feature vector and `"Probabilities"` to get one `class -> p` rule
per class. It also answers property queries such as `"Method"` and `"FeatureCount"`.
`Classify` declines a single-class training set (not a classification problem), so a
`ClassifierFunction` always has `k >= 2`. It is reusable on inputs it was not trained
on — that is the whole point of returning a function rather than labels.

**Attributes:** `Protected`.

## References

- Source: [`src/ml/classify.c`](https://github.com/stblake/mathilda/blob/main/src/ml/classify.c)
- Specification: [`docs/spec/builtins/machine-learning.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/machine-learning.md)
- Tests: [`tests/test_ml_classify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_classify.c)

## Notes & additional examples

### Notes

A `ClassifierFunction` is produced by `Classify`; it is not written by hand. With `c` a
classifier for `d` features:

| Call | Result |
|---|---|
| `c[x]` | the predicted class of the feature vector `x`; for one feature `x` may be a plain number |
| `c[{x1, x2, ...}]` | the predicted class of each example |
| `c[x, "Decision"]` | the same as `c[x]` |
| `c[x, "Probabilities"]` | a rule `class -> p` for each class |
| `c[x, "TopProbabilities"]` | those rules sorted by probability, without the zero ones |
| `c[x, {"TopProbabilities", n}]` | at most `n` of them |
| `c["Method"]`, `c["Classes"]`, `c["FeatureCount"]` | properties |
| `c["NeighborCount"]` | the number of neighbours, for `"NearestNeighbors"` only |

- An unknown property, or a vector of the wrong length, leaves the expression unevaluated.
- The methods are those of `Classify`: `"NearestNeighbors"`, `"NaiveBayes"`, `"LogisticRegression"`, `"DecisionTree"` and `"RandomForest"`.
- See also `Classify`, `PredictorFunction`.
