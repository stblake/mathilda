### Worked examples

```mathematica
In[1]:= VectorQ[{1, 2, 3}]  (* A list without sublists *)
In[2]:= VectorQ[{{1, 2}, {3, 4}}]  (* A matrix is not a vector *)
In[3]:= VectorQ[{a, b + c, f[x]}]  (* Elements may be any expressions other than lists *)
In[4]:= VectorQ[{}]  (* The empty list counts *)
In[5]:= VectorQ[x]  (* A symbol is not a list *)
In[6]:= VectorQ[{1, 2.5, Pi}, NumericQ]  (* With a test, each element must pass it *)
In[7]:= VectorQ[{1, 2, x}, NumberQ]  (* One element fails *)
In[8]:= VectorQ[{{1, 2}, {3}}, ListQ]  (* The test replaces the condition that elements are not lists *)
In[9]:= VectorQ[SparseArray[{1 -> 5}, 4]]  (* A sparse array of rank 1 *)
In[10]:= norm[v_?VectorQ] := Sqrt[v . v]; {norm[{3, 4}], norm[7]}  (* Guarding a definition *)
```

### Notes

`VectorQ[expr]` gives `True` if `expr` is a list none of whose elements is a list, or a sparse or
numeric array of rank 1. `VectorQ[expr, test]` gives `True` if `expr` is a list and `test` gives
`True` for every element. A test that stays unevaluated counts as failed. For a list of
numbers, `VectorQ[v, NumberQ]` is the usual check before numerical work.
