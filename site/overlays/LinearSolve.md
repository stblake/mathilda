---
status: Stable
references:
  - "G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013 — solving linear systems by Gaussian elimination."
  - "L. N. Trefethen and D. Bau III, *Numerical Linear Algebra*, SIAM, 1997 — LU factorisation and triangular solves."
---
### Worked examples

```mathematica
In[1]:= LinearSolve[{{1, 2}, {3, 4}}, {5, 6}]
Out[1]= {-4, 9/2}
```

```mathematica
In[1]:= LinearSolve[{{2, 0}, {0, 4}}, {6, 8}]
Out[1]= {3, 2}
```

```mathematica
In[1]:= LinearSolve[{{1, 1, 1}, {1, 2, 4}, {1, 3, 9}}, {a, b, c}]
Out[1]= {3 a - 3 b + c, -5/2 a + 4 b - 3/2 c, 1/2 a - b + 1/2 c}
```

```mathematica
In[1]:= LinearSolve[{{1, c}, {c, 1}}, {1, 0}]
Out[1]= {1/(1 - c^2), -c/(1 - c^2)}
```

```mathematica
In[1]:= LinearSolve[{{1, 2}, {3, 4}}, {{1, 0}, {0, 1}}]
Out[1]= {{-2, 1}, {3/2, -1/2}}
```

```mathematica
In[1]:= LinearSolve[{{1, 2}, {2, 4}}, {1, 3}]  (* inconsistent: the message LinearSolve::nosol is given and the call stays unevaluated *)
Out[1]= LinearSolve[{{1, 2}, {2, 4}}, {1, 3}]
```

```mathematica
In[7]:= LinearSolve[{{1, 2, 3}}, {6}]  (* an underdetermined system: one solution, with the free unknowns 0 *)
In[8]:= f = LinearSolve[{{1, 2}, {3, 4}}]; {f[{5, 6}], f[{1, 0}]}  (* with the matrix alone, a reusable solver for several right-hand sides *)
In[9]:= LinearSolve[{{2, 1}, {1, 3}}, {1, 0}, Modulus -> 7]  (* the solution over the integers modulo 7 *)
In[10]:= Mod[{{2, 1}, {1, 3}} . {2, 4}, 7]  (* check *)
In[11]:= LinearSolve[{{2., 1}, {1, 3}}, {1, 0}, Method -> "Cholesky"]  (* a symmetric positive definite machine matrix *)
In[12]:= LinearSolve[{{a, b}, {b, a}}, {1, 0}, Method -> "CofactorExpansion"]  (* Cramer's rule on a small symbolic system *)
In[13]:= LinearSolve[{{1, 2}, {3, 4}}, {1, 2}, ZeroTest -> Automatic]  (* Automatic is the only accepted zero test *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | The algorithm; see the list below. |
| `Modulus` | `0` | `0` is the ordinary solve. An integer `p >= 2` solves over the integers modulo `p`, for integer entries or rationals with an invertible denominator. A prime `p` always works; for a composite `p` the elimination needs an invertible pivot in every column it uses, otherwise the call stays unevaluated. |
| `ZeroTest` | `Automatic` | Only `Automatic` is accepted: an entry is zero when it is 0 after expansion as a polynomial in its symbols, or is an exact constant equal to 0. Any other value gives a message and leaves the call unevaluated. |

Values of `Method`:

- `Automatic`: chosen from the entries. Machine numbers use an LU factorisation, arbitrary precision numbers an LU at that precision, algebraic numbers elimination in their number field, and other exact or symbolic entries `"DivisionFreeRowReduction"`.
- `"DivisionFreeRowReduction"`: fraction-free elimination. Use it for exact and symbolic matrices, where fractions would swell.
- `"OneStepRowReduction"`: ordinary Gauss-Jordan elimination with one division per pivot.
- `"CofactorExpansion"`: Cramer's rule. Only for small square nonsingular systems.
- `"Cholesky"`: for a symmetric positive definite machine matrix, dense or sparse.
- `"Multifrontal"`: a direct sparse factorisation, for large sparse machine matrices.
- `"Krylov"`: an iterative method, for very large sparse machine matrices. `{"Krylov", opts}` passes settings to it. An exact system is solved exactly instead, with a message.

### Notes

- `LinearSolve[m, b]` returns an `x` with `m . x == b`. Exact input gives an exact answer. The right-hand side may be a matrix, one column per system, giving a matrix of solutions; `LinearSolve[m, IdentityMatrix[n]]` is the inverse.
- An inconsistent system gives `LinearSolve::nosol` and stays unevaluated. Use `LeastSquares` for the best approximate solution.
- An underdetermined system gives one solution with every free unknown 0; add vectors of `NullSpace[m]` for the others.
- `LinearSolve[m]` returns a `LinearSolveFunction` that is applied to right-hand sides.
