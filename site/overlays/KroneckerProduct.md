### Worked examples

```mathematica
In[1]:= KroneckerProduct[{{1, 2}, {3, 4}}, {{0, 1}, {1, 0}}]  (* the block matrix of a[[i, j]] b *)
```

```mathematica
In[1]:= KroneckerProduct[{{a, b}}, {{x}, {y}}]  (* symbolic entries *)
```

```mathematica
In[1]:= KroneckerProduct[{1, 2}, {3, 4, 5}]  (* two vectors give the outer product *)
```

```mathematica
In[1]:= KroneckerProduct[{{1, 2}}, {1, 2}]  (* a vector after a matrix acts as a row *)
```

```mathematica
In[1]:= KroneckerProduct[IdentityMatrix[2], {{1., 2.}, {3., 4.}}]  (* a machine operand gives a packed machine result *)
```

```mathematica
In[1]:= KroneckerProduct[{{10^10}}, {{10^10, 1}}]  (* integer products that overflow int64 stay exact *)
```

```mathematica
In[1]:= Head[KroneckerProduct[SparseArray[{{1, 0}, {0, 1}}], {{1, 2}, {3, 4}}]]  (* a sparse operand gives a SparseArray *)
```

### Notes

- For two matrices, the result is the `(m p) × (n q)` block matrix with blocks `a[[i, j]] b`. Two vectors give their outer product, and a vector after a matrix is treated as a row.
- Three or more arguments fold from the left. Every argument except the last must then have rank 1 or 2.
- A machine operand gives a packed machine result. Integer products stay exact past the `int64` range. A ragged operand gives `KroneckerProduct::rect`.
- A SparseArray operand gives a SparseArray. Machine operands compile in `Compile[]`. Attributes: `Protected`.
