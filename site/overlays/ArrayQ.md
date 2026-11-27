### Worked examples

```mathematica
In[1]:= ArrayQ[{{1, 2}, {3, 4}}]  (* a full rectangular array *)
```

```mathematica
In[1]:= ArrayQ[{{1, 2}, {3}}]  (* a ragged list is not *)
```

```mathematica
In[1]:= ArrayQ[{{1, 2}, {3, 4}}, 2]  (* the second argument tests the depth *)
```

```mathematica
In[1]:= ArrayQ[{{1, 2}, {3, 4}}, 1 | 2]  (* the depth may be any pattern *)
```

```mathematica
In[1]:= ArrayQ[{{1, 2}, {3, 4}}, _, IntegerQ]  (* a third argument tests every element *)
```

```mathematica
In[1]:= ArrayQ[{{1, 2.5}, {3, 4}}, 2, IntegerQ]  (* one element fails the test *)
```

```mathematica
In[1]:= ArrayQ[{{1, 2}, {3, 4}}, 1, VectorQ]  (* at depth 1 the elements are the rows *)
```

```mathematica
In[1]:= {ArrayQ[{}], ArrayQ[x], ArrayQ[SparseArray[{{1, 0}, {0, 1}}]]}  (* the empty list is an array; an atom is not; a SparseArray is *)
```

### Notes

- `ArrayQ[e]` is `True` for a full rectangular array: every leaf at the same depth with no List below it. `{}` is an array, and an atom is not.
- `ArrayQ[e, patt]` also requires the depth to match `patt`. `ArrayQ[e, patt, test]` additionally requires `test` to give `True` on every part at that depth.
- SparseArray, `NDArray` and LinkedList arguments are checked without converting them to Lists. Attributes: `Protected`.
