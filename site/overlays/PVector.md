### Worked examples

```mathematica
In[1]:= v = PVector[{1, 2, 3}]  (* a persistent vector; it prints its length only *)
```

```mathematica
In[1]:= w = Append[v, 4]; {Normal[v], Normal[w]}  (* appending returns a new vector; the old one is unchanged *)
```

```mathematica
In[1]:= u = v; u[[1]] = 100; {Normal[u], Normal[v]}  (* assigning a part also leaves other holders untouched *)
```

```mathematica
In[1]:= {v[[2]], Length[w], Total[w], Last[v]}  (* reads and reductions answer as for a List *)
```

```mathematica
In[1]:= {Head[Map[#^2 &, w]], Head[w + 1], Head[Sort[w]]}  (* structural and Listable heads return a PVector *)
```

```mathematica
In[1]:= big = Fold[Append, PVector[], Range[1000]]; {Length[big], big[[777]]}  (* repeated Append is O(log32 n) each *)
```

```mathematica
In[1]:= p = PVector[{1, 2}]; AppendTo[p, 3]; Normal[p]  (* with AppendTo, the variable is rebound *)
```

```mathematica
In[1]:= {PVector[], PVector[5]}  (* the empty vector; a non-list argument stays unevaluated *)
```

### Notes

- An immutable persistent vector. `Append`, `Prepend`, `Most`, `Rest` and Part assignment give a new vector that shares untouched storage with the old one, so keeping old versions costs nothing extra.
- Indexing, `Append` and Part assignment are `O(log32 n)`, which is effectively constant. Storage is unboxed while every element is a machine integer or real.
- Structural heads (`Map`, `Select`, `Sort`, `Take`, …) and `Listable` arithmetic return a `PVector`. Reductions (`Total`, `Max`, `Count`) give the same answer as for the List. `Normal` gives the List.
- A non-list argument stays unevaluated. It prints as `PVector[<n>]`. Attributes: `Protected`.
