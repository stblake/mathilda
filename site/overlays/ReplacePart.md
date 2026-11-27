### Worked examples

```mathematica
In[1]:= ReplacePart[{a, b, c, d}, {1 -> x, -1 -> y}]  (* negative positions count from the end *)
```

```mathematica
In[1]:= ReplacePart[{{1, 2}, {3, 4}}, {2, 1} -> 0]  (* a position list reaches deeper levels *)
```

```mathematica
In[1]:= ReplacePart[{{1, 2}, {3, 4}}, {_, 2} -> 0]  (* a position may be a pattern *)
```

```mathematica
In[1]:= ReplacePart[{a, b, c}, i_ :> i^2]  (* a delayed rule sees the matched index *)
```

```mathematica
In[1]:= ReplacePart[f[a, b, c], 0 -> g]  (* position 0 is the head *)
```

```mathematica
In[1]:= ReplacePart[<|"x" -> 1, "y" -> 2|>, "y" -> 20]  (* an association is addressed by key *)
```

```mathematica
In[1]:= ReplacePart[Range[5], {2 -> 0, 2 -> 9}]  (* of two rules for one position the first wins *)
```

```mathematica
In[1]:= ReplacePart[2 -> x][{a, b, c}]  (* the operator form *)
```

### Notes

- `ReplacePart[expr, pos -> new]` and lists of such rules; positions may be integers (negative from the end, 0 the head), position lists, lists of position lists, or patterns. With `:>` the replacement is evaluated per match and sees the bound index.
- A position that does not exist is ignored; the first of several rules for one position wins. An association is addressed by key, and replacement there is replace-only (absent keys are not added).
- The legacy `ReplacePart[expr, new, pos]` and `ReplacePart[expr, new, pos, npos]` forms and the operator form `ReplacePart[rules][expr]` are supported. A LinkedList gives a new LinkedList, copying the untouched elements in chunks.
- Attributes: `Protected`.
