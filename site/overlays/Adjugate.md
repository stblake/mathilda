### Worked examples

```mathematica
In[1]:= m = {{1, 2, 0}, {3, 1, 4}, {0, 5, 2}}; Adjugate[m]  (* an exact integer matrix gives an exact cofactor matrix *)
```

```mathematica
In[1]:= Adjugate[m] . m == Det[m] IdentityMatrix[3]  (* the defining identity *)
```

```mathematica
In[1]:= Adjugate[{{a, b}, {c, d}}]  (* the symbolic 2×2 case: swap the diagonal, negate the off-diagonal *)
```

```mathematica
In[1]:= Adjugate[{{1, 2}, {2, 4}}]  (* defined for a singular matrix, where Det[m] Inverse[m] is not *)
```

```mathematica
In[1]:= Adjugate[N[{{1, 2}, {2, 4}}]]  (* machine singular input goes through the SVD form, so it stays exact *)
```

```mathematica
In[1]:= Chop[Adjugate[N[m]] - Adjugate[m]]  (* the machine LU path agrees with the exact answer *)
```

### Notes

- `Adjugate[m]` is the transpose of the cofactor matrix, so `Adjugate[m] . m == Det[m] IdentityMatrix[n]`. It is defined for singular matrices too.
- Machine matrices use one LU factorization (`det(A) A^-1`) when well conditioned, and an SVD form near singularity. A singular machine matrix therefore still gives an accurate adjugate.
- Exact rational matrices of order 4 or more use `Det[m] Inverse[m]`. Smaller and symbolic matrices use cofactor determinants.
- A non-square argument stays unevaluated with `Adjugate::matsq`. Attributes: `Protected`.
- Packed, `NDArray` and `Compile[]` arguments share the machine kernel. See also: `Minors`, `Det`, `Inverse`.
