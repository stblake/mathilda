### Worked examples

```mathematica
In[1]:= MatrixExp[{{1, 1}, {0, 1}}]  (* a Jordan block: the exact engine sums derivatives over the Jordan form *)
```

```mathematica
In[1]:= MatrixExp[{{0, 1}, {-1, 0}}]  (* a real matrix with eigenvalues ±I gives a real rotation *)
```

```mathematica
In[1]:= MatrixExp[{{0, 1}, {0, 0}} s]  (* a nilpotent symbolic matrix: the series terminates *)
```

```mathematica
In[1]:= MatrixExp[{{2, 0}, {0, 3}}]  (* diagonal input exponentiates entry by entry *)
```

```mathematica
In[1]:= Chop[MatrixExp[N[{{0, Pi}, {-Pi, 0}}]]]  (* machine input uses Padé scaling and squaring *)
```

```mathematica
In[1]:= Chop[MatrixExp[N[{{0, 1}, {-1, 0}}]] - N[{{Cos[1], Sin[1]}, {-Sin[1], Cos[1]}}]]  (* the machine answer agrees with the exact one *)
```

```mathematica
In[1]:= MatrixExp[{{0, 1}, {0, 0}}, {a, b}]  (* a second argument gives the action MatrixExp[m] . v *)
```

### Notes

- Exact input goes through the Jordan form, so Jordan blocks give derivative terms. A real matrix with complex eigenvalues gets a real answer with `Cos` and `Sin`.
- Machine input uses Padé scaling and squaring. MPFR input keeps its precision. Packed, `NDArray` and `Compile[]` share the machine kernel.
- `MatrixExp[m, v]` gives `MatrixExp[m] . v`. For machine input it is computed directly as the action on `v`, without forming the exponential.
- A non-square argument gives `MatrixExp::matsq`. Attributes: `Protected`. See also: `MatrixLog`, `MatrixFunction`, `MatrixPower`.
