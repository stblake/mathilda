### Worked examples

```mathematica
In[1]:= Orthogonalize[{{1, 0, 1}, {1, 1, 0}}]  (* Gram–Schmidt with exact radicals *)
```

```mathematica
In[1]:= Orthogonalize[{{3, 4}, {1, 0}}]  (* a rational orthonormal basis *)
```

```mathematica
In[1]:= Orthogonalize[{{1, 2}, {2, 4}, {0, 1}}]  (* a dependent vector becomes a zero vector; outputs match inputs one for one *)
```

```mathematica
In[1]:= Orthogonalize[{1, x, x^2}, Integrate[#1 #2, {x, -1, 1}] &]  (* a custom inner product: normalized Legendre polynomials *)
```

```mathematica
In[1]:= Orthogonalize[{{a, b}, {c, d}}][[1]]  (* symbolic entries use the Hermitian inner product *)
```

```mathematica
In[1]:= q = Orthogonalize[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]]; Norm[q . Transpose[q] - IdentityMatrix[3]] < 10^-12  (* machine input: modified Gram–Schmidt with reorthogonalization *)
```

```mathematica
In[1]:= q2 = Orthogonalize[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}], Method -> "Householder"]; Norm[q2 . Transpose[q2] - IdentityMatrix[3]] < 10^-12  (* the Householder method *)
```

### Notes

- Gram–Schmidt orthonormalization under `u . Conjugate[v]`, or under a supplied inner product `f[u, v]`. With a supplied `f`, the elements need not be vectors.
- There are as many outputs as inputs. A vector dependent on earlier ones becomes a zero vector.
- `Method` (`"GramSchmidt"`, `"ModifiedGramSchmidt"`, `"Householder"`, `"Reorthogonalization"`) and `Tolerance` only affect machine input. Exact and symbolic input always takes the classical formula.
- Machine input runs one kernel for List, packed, `NDArray` and `Compile[]`. Attributes: `Protected`.
