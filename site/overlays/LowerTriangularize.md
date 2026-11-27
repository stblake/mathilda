### Worked examples

```mathematica
In[1]:= m = Partition[Range[12], 4]; LowerTriangularize[m]  (* zero everything above the leading diagonal *)
```

```mathematica
In[1]:= LowerTriangularize[m, -1]  (* keep the entries strictly below the diagonal *)
```

```mathematica
In[1]:= LowerTriangularize[m, 1]  (* keep one superdiagonal as well *)
```

```mathematica
In[1]:= LowerTriangularize[{{a, b}, {c, d}}]  (* symbolic entries *)
```

```mathematica
In[1]:= LowerTriangularize[N[{{1, 2}, {3, 4}}]]  (* a machine matrix gets the machine zero 0. *)
```

```mathematica
In[1]:= LowerTriangularMatrixQ[LowerTriangularize[m]]  (* the result passes the matching predicate *)
```

```mathematica
In[1]:= Head[LowerTriangularize[SparseArray[{{1, 2}, {3, 4}}]]]  (* a SparseArray stays sparse *)
```

### Notes

- `LowerTriangularize[m, k]` keeps the entries with `column - row ≤ k` and sets the rest to zero. `k` defaults to `0`, and `m` may be rectangular.
- The zero is the machine `0.` when `m` holds any machine number, otherwise exact `0`.
- Packed and `NDArray` input keep their buffer, a SparseArray stays sparse, and the machine case compiles in `Compile[]`. Attributes: `Protected`.
- See also: `UpperTriangularize`, `LowerTriangularMatrixQ`.
