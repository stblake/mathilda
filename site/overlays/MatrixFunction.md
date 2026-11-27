### Worked examples

```mathematica
In[1]:= MatrixFunction[f, {{1, 1}, {0, 1}}]  (* an undefined function keeps its derivative on the superdiagonal *)
```

```mathematica
In[1]:= MatrixFunction[Sqrt, {{4, 0}, {0, 9}}]  (* the principal square root *)
```

```mathematica
In[1]:= MatrixFunction[Sin, {{0, Pi}, {0, 0}}]  (* a nilpotent argument: the sine series stops after its linear term *)
```

```mathematica
In[1]:= MatrixFunction[Cos, {{0, 1}, {-1, 0}}]  (* the eigenvalues are ±I, and Cos[±I] = Cosh[1] *)
```

```mathematica
In[1]:= MatrixFunction[#^2 &, {{1, 2}, {3, 4}}] == {{1, 2}, {3, 4}} . {{1, 2}, {3, 4}}  (* a polynomial function is the matrix polynomial *)
```

```mathematica
In[1]:= s = MatrixFunction[Sqrt, N[{{5, 4}, {4, 5}}]]; Norm[s . s - {{5, 4}, {4, 5}}] < 10^-12  (* a machine square root *)
```

```mathematica
In[1]:= Round[s, 10^-9]  (* the exact root is {{2, 1}, {1, 2}} *)
```

### Notes

- `MatrixFunction[f, m]` is the primary matrix function: `f` applied through the Jordan form, using derivatives of `f` on Jordan blocks.
- An undefined `f` stays symbolic, with `Derivative[k][f]` at the eigenvalues.
- `Exp`, `Log` and `Sqrt` reuse the `MatrixExp`, `MatrixLog` and principal-root kernels. Other machine functions use Schur–Parlett.
- `Compile[]` does not lower `MatrixFunction` with a general function. Use `MatrixExp` or `MatrixLog` inside compiled code. Attributes: `Protected`.
