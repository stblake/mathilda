### Worked examples

```mathematica
In[1]:= m = Partition[Range[12], 4]; UpperTriangularize[m]  (* zero everything below the leading diagonal; rectangular input is fine *)
```

```mathematica
In[1]:= UpperTriangularize[m, 1]  (* keep the entries strictly above the diagonal *)
```

```mathematica
In[1]:= UpperTriangularize[m, -1]  (* keep one subdiagonal as well *)
```

```mathematica
In[1]:= UpperTriangularize[N[{{1, 2}, {3, 4}}]]  (* a machine matrix gets the machine zero 0. *)
```

```mathematica
In[1]:= UpperTriangularize[m, -1] + LowerTriangularize[m, -2] == m  (* the two heads split a matrix *)
```

```mathematica
In[1]:= Developer`PackedArrayQ[UpperTriangularize[Developer`ToPackedArray[N[m]]]]  (* a packed input stays packed *)
```

```mathematica
In[1]:= Head[UpperTriangularize[SparseArray[{{1, 2}, {3, 4}}]]]  (* a SparseArray stays sparse *)
```

### Notes

- `UpperTriangularize[m, k]` keeps the entries with `column - row ≥ k` and sets the rest to zero. `k` defaults to `0`, and `m` may be rectangular.
- The zero is the machine `0.` when `m` holds any machine number, otherwise exact `0`.
- Packed and `NDArray` input keep their buffer, a SparseArray stays sparse, and the machine case compiles in `Compile[]`. Attributes: `Protected`.
- See also: `LowerTriangularize`, `UpperTriangularMatrixQ`.
