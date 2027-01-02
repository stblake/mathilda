### Worked examples

```mathematica
In[1]:= c = Classify[{1 -> "low", 2 -> "low", 9 -> "high", 10 -> "high"}]  (* Classify returns a ClassifierFunction, printed without its data *)
In[2]:= c[1.5]  (* apply it to a new point *)
In[3]:= c[{1.5, 9.2}]  (* or to several points at once *)
In[4]:= c[1.5, "Probabilities"]  (* one rule for each class *)
In[5]:= {c["Method"], c["Classes"], c["FeatureCount"], c["NeighborCount"]}  (* properties of the fitted classifier *)
In[6]:= m = Classify[{{0, 0} -> a, {1, 0} -> a, {5, 5} -> b, {6, 5} -> b}, Method -> "LogisticRegression"]; m[{1, 1}]  (* two features and another method *)
In[7]:= m[{1, 1}, "TopProbabilities"]  (* classes of nonzero probability, most likely first *)
```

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
