### Worked examples

```mathematica
In[1]:= GeometricMean[{2, 8}]  (* The square root of 2*8 *)
In[2]:= GeometricMean[{1, 2, 3, 4}]  (* Exact data gives an exact result *)
In[3]:= GeometricMean[{1., 2., 3., 4.}]
In[4]:= GeometricMean[{a, b, c}]  (* Symbolic elements *)
In[5]:= GeometricMean[{{1, 2}, {4, 8}, {16, 32}}]  (* A matrix gives the mean of each column *)
```

```mathematica
In[1]:= GeometricMean[{10.^200, 10.^250}]  (* Logarithms are used for approximate data, so the product does not overflow *)
In[2]:= GeometricMean[{1.10, 0.95, 1.20}]  (* Application: yearly growth factors; the constant factor with the same total growth *)
In[3]:= {HarmonicMean[{1., 4., 7.}], GeometricMean[{1., 4., 7.}], Mean[{1., 4., 7.}]}  (* For positive data the three means are in this order *)
In[4]:= GeometricMean[{0, 3, 5}]  (* A zero makes the mean zero *)
In[5]:= GeometricMean[{}]  (* There is no mean of an empty list, so this stays unevaluated *)
```

### Notes

`GeometricMean[list]` is the `n`-th root of the product of the `n` elements. It is the right average for ratios and growth factors. It is meant for positive data; with an odd number of negative elements the root is usually complex.

Attribute: `Protected`. See also: `HarmonicMean`, `Mean`, `RootMeanSquare`.
