### Worked examples

```mathematica
In[1]:= MatrixLog[{{E, E}, {0, E}}]  (* inverts MatrixExp[{{1, 1}, {0, 1}}] *)
```

```mathematica
In[1]:= MatrixLog[{{1, 1}, {0, 1}}]  (* the logarithm of a unipotent matrix is nilpotent *)
```

```mathematica
In[1]:= MatrixLog[{{4, 0}, {0, 9}}]  (* diagonal input: the scalar logarithm on the diagonal *)
```

```mathematica
In[1]:= MatrixExp[MatrixLog[{{2, 1}, {0, 3}}]]  (* an exact round trip *)
```

```mathematica
In[1]:= l = MatrixLog[N[{{2, 1}, {1, 3}}]]; Norm[MatrixExp[l] - {{2, 1}, {1, 3}}] < 10^-12  (* machine input: inverse scaling and squaring on the Schur form *)
```

```mathematica
In[1]:= Chop[MatrixLog[N[{{-1, 0}, {0, -1}}]]]  (* negative eigenvalues land on the principal branch, +I Pi *)
```

```mathematica
In[1]:= MatrixLog[{{0, 0}, {0, 1}}]  (* a singular matrix has no logarithm and stays unevaluated *)
```

### Notes

- The result is the principal logarithm. A negative real eigenvalue maps to `Log[|λ|] + I Pi`.
- A singular matrix has no logarithm, so the call stays unevaluated: `MatrixLog::fnand` for exact input, `MatrixLog::zegev` for machine input.
- Machine input uses inverse scaling and squaring on the Schur form. MPFR input keeps its precision, and exact input goes through the Jordan form.
- `MatrixLog` inverts `MatrixExp` on the principal branch. The examples recover `m` exactly for exact input and to rounding error for machine input. Attributes: `Protected`.
