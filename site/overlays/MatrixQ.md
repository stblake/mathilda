### Worked examples

```mathematica
In[1]:= MatrixQ[{{1, 2}, {3, 4}}]  (* Rows of equal length *)
In[2]:= MatrixQ[{1, 2, 3}]  (* A vector is not a matrix *)
In[3]:= MatrixQ[{{1, 2}, {3}}]  (* Rows of different length *)
In[4]:= MatrixQ[{{a, b, c}}]  (* One row is enough *)
In[5]:= MatrixQ[{{{1}, {2}}, {{3}, {4}}}]  (* A rank-3 array has lists as entries *)
In[6]:= MatrixQ[{{1, 2}, {3, x}}, NumberQ]  (* With a test, every entry must pass it *)
In[7]:= MatrixQ[IdentityMatrix[3], IntegerQ]  (* An integer matrix *)
In[8]:= MatrixQ[{}]  (* The empty list has no rows *)
In[9]:= MatrixQ[SparseArray[{{1, 1} -> 1}, {3, 3}]]  (* A sparse array of rank 2 *)
In[10]:= tr[m_?MatrixQ] := Sum[m[[i, i]], {i, Length[m]}]; {tr[{{1, 2}, {3, 4}}], tr[{1, 2}]}  (* Guarding a definition *)
```

### Notes

`MatrixQ[expr]` gives `True` if `expr` is a list of lists of equal length whose entries are not
lists, or a sparse or numeric array of rank 2. `MatrixQ[expr, test]` instead requires `test` to
give `True` for each entry. The numbers of rows and columns may differ.
