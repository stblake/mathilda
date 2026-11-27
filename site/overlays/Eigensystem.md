### Worked examples

```mathematica
In[1]:= Eigensystem[{{2, 1}, {1, 2}}]  (* eigenvalues and eigenvectors from one computation, in matching order *)
```

```mathematica
In[1]:= Eigensystem[{{p, q}, {q, p}}]  (* symbolic entries *)
```

```mathematica
In[1]:= Eigensystem[{{2, 0, 0}, {0, 3, 4}, {0, 4, 9}}]  (* values sorted by decreasing magnitude *)
```

```mathematica
In[1]:= Eigensystem[{{1, 1}, {0, 1}}]  (* a defective matrix: the missing eigenvector is a zero vector *)
```

```mathematica
In[1]:= Eigensystem[{{0, 1}, {-1, 0}}]  (* a real matrix with complex eigenvalues *)
```

```mathematica
In[1]:= Eigensystem[{{2, 0, 0}, {0, 3, 4}, {0, 4, 9}}, -1]  (* a count spec: -1 keeps the smallest pair *)
```

```mathematica
In[1]:= mn = N[{{2, 0, 0}, {0, 3, 4}, {0, 4, 9}}]; {vals, vecs} = Eigensystem[mn]; Chop[vals]  (* machine input goes to LAPACK *)
```

```mathematica
In[1]:= Table[Norm[mn . vecs[[k]] - vals[[k]] vecs[[k]]] < 10^-12, {k, 3}]  (* each pair satisfies m v = λ v *)
```

### Notes

- `Eigensystem[m]` is `{Eigenvalues[m], Eigenvectors[m]}`, computed from one decomposition, so the pairs always correspond.
- Exact eigenvalues are sorted by decreasing absolute value. A defective eigenvalue gets zero vectors to keep the lists the same length.
- A second argument `k`, `-k` or `UpTo[k]` keeps the first or last pairs. `Eigensystem[{m, a}]` solves the generalized problem `m v = λ a v`.
- Machine eigenvector signs and phases come from LAPACK, so compare residuals rather than printed vectors. `Eigensystem` is not lowered by `Compile[]`. Attributes: `Protected`.
