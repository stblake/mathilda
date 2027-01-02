### Worked examples

```mathematica
In[1]:= Take[{a, b, c, d}, UpTo[2]]  (* two elements are available, so two are taken *)
In[2]:= Take[{a, b}, UpTo[5]]  (* fewer than five are available, so all are taken *)
In[3]:= Take[{{1, 2, 3}, {4, 5, 6}}, UpTo[5], UpTo[2]]  (* in each dimension of a matrix *)
In[4]:= Partition[{a, b, c, d, e}, UpTo[2]]  (* the last block may be shorter; Partition with 2 would drop e *)
In[5]:= {a, b, c}[[1 ;; UpTo[5]]]  (* as the end of a span *)
In[6]:= StringTake["abc", UpTo[5]]  (* characters of a string *)
In[7]:= TakeLargest[{3, 1, 2}, UpTo[5]]
In[8]:= Eigenvalues[{{2, 0}, {0, 3}}, UpTo[5]]  (* at most five eigenvalues of a 2 by 2 matrix *)
```

### Notes

`UpTo[n]` is a count that means "`n`, or as many as there are". It is used in place of a
plain number, for which asking for too many elements is an error.

- It is accepted by `Take`, `Drop`, `Partition`, `Part` spans, `StringTake`, `StringPartition`, `TakeLargest` and its relatives, `RandomSample`, `FindClusters`, and the functions that compute some eigenvalues or singular values.
- `n` must be a nonnegative integer. `UpTo` counts from the beginning; there is no form for the last `n` elements.
- On its own `UpTo[n]` has no value.
