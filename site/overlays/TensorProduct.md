### Worked examples

```mathematica
In[1]:= TensorProduct[{1, 2}, {3, 4}]  (* the outer product of two vectors *)
```

```mathematica
In[1]:= Dimensions[TensorProduct[{1, 2}, {{1, 0}, {0, 1}}]]  (* ranks add: a vector times a matrix is rank 3 *)
```

```mathematica
In[1]:= TensorProduct[2, {1, 2}]  (* a number factor multiplies *)
```

```mathematica
In[1]:= TensorProduct[x, {1, 2}]  (* a symbol stays a formal factor *)
```

```mathematica
In[1]:= TensorProduct[{1., 2.}, {3, 4}]  (* one machine factor makes the result machine *)
```

```mathematica
In[1]:= {TensorProduct[], TensorProduct[2, 3]}  (* the empty product is 1; scalars just multiply *)
```

```mathematica
In[1]:= Head[TensorProduct[SparseArray[{1 -> 1}, 3], {1, 2}]]  (* a sparse factor gives a SparseArray *)
```

### Notes

- For arrays, the result is the full outer product, of rank `r1 + r2 + …`. Numbers (including exact constants such as `Pi`) multiply, and symbols stay formal factors.
- Attributes: `Flat`, `OneIdentity`, `Protected`. `TensorProduct[t]` is `t` and `TensorProduct[]` is `1`.
- The product is computed by `Outer[Times, …]`, so packed and sparse factors keep their representation. Any SparseArray factor gives a SparseArray.
- `Compile[]` lowers the two-array machine case. See also: `KroneckerProduct`, `Outer`.
