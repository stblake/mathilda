### Worked examples

```mathematica
In[1]:= Projection[{1, 2, 3}, {1, 0, 1}]  (* the component of the first vector along the second *)
```

```mathematica
In[1]:= Projection[{x, y}, {1, 1}]  (* symbolic entries *)
```

```mathematica
In[1]:= Projection[{1, I}, {1, 1}]  (* complex vectors use u . Conjugate[v] *)
```

```mathematica
In[1]:= Projection[{1., 2., 3.}, {1., 0., 1.}]  (* machine vectors run one packed kernel *)
```

```mathematica
In[1]:= Projection[{1, 2}, {0, 0}]  (* projecting onto the zero vector gives the zero vector *)
```

```mathematica
In[1]:= Projection[{1, 2, 3}, {1, 0, 1}, (2 #1 . #2) &]  (* a custom inner product; a scale factor cancels *)
```

```mathematica
In[1]:= Projection[{1, 2}, {1, 2, 3}]  (* vectors of different lengths stay unevaluated *)
```

### Notes

- `Projection[u, v]` is `((u . Conjugate[v]) / (v . Conjugate[v])) v`. With a third argument `f`, it is `f[u, v] / f[v, v] v`.
- Projecting onto the zero vector gives the zero vector. Vectors of different lengths stay unevaluated (`Projection::prnv`).
- Machine vectors share one kernel across List, packed, `NDArray` and `Compile[]`. Exact entries stay exact. Attributes: `Protected`.
