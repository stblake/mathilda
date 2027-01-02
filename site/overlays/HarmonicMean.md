### Worked examples

```mathematica
In[1]:= HarmonicMean[{2, 6}]  (* 2/(1/2 + 1/6) *)
In[2]:= HarmonicMean[{1, 2, 3, 4}]  (* Exact data gives an exact result *)
In[3]:= HarmonicMean[{1., 2., 3., 4.}]
In[4]:= HarmonicMean[{a, b}]  (* Symbolic elements *)
In[5]:= HarmonicMean[{{1, 2}, {3, 4}}]  (* A matrix gives the mean of each column *)
```

```mathematica
In[1]:= HarmonicMean[{60, 40}]  (* Application: a trip at 60 km/h and back at 40 km/h has this average speed *)
In[2]:= 1/Mean[1/{60, 40}]  (* It is the reciprocal of the mean of the reciprocals *)
In[3]:= HarmonicMean[{9/10, 3/5}]  (* The F1 score of a classifier with precision 9/10 and recall 3/5 *)
In[4]:= HarmonicMean[{2, 8}] Mean[{2, 8}] == GeometricMean[{2, 8}]^2  (* For two numbers the harmonic and arithmetic means multiply to the squared geometric mean *)
In[5]:= HarmonicMean[{}]  (* Undefined for an empty list, so this stays unevaluated *)
```

### Notes

`HarmonicMean[list]` is `n/Total[1/list]`. Use it to average rates over equal distances or amounts. An exact zero in the data makes a reciprocal infinite.

Attribute: `Protected`. See also: `GeometricMean`, `Mean`.
