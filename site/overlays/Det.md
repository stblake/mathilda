---
status: Stable
references:
  - "G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013 — Gaussian elimination and the LU view of the determinant."
---
### Worked examples

```mathematica
In[1]:= Det[{{1, 2}, {3, 4}}]
Out[1]= -2
```

```mathematica
In[1]:= Det[{{2, 0, 0}, {0, 3, 0}, {0, 0, 4}}]
Out[1]= 24
```

```mathematica
In[1]:= Det[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]
Out[1]= -3
```

```mathematica
In[1]:= Det[{{a, b}, {c, d}}]
Out[1]= -b c + a d
```

```mathematica
In[1]:= Det[{{1, 1, 1}, {a, b, c}, {a^2, b^2, c^2}}]
Out[1]= -a^2 b + a b^2 + a^2 c - b^2 c - a c^2 + b c^2
```

```mathematica
In[1]:= Det[Table[1/(i + j - 1), {i, 4}, {j, 4}]]
Out[1]= 1/6048000
```

```mathematica
In[1]:= Det[{{N[Pi, 40], 1}, {1, N[E, 40]}}]
Out[1]= 7.5397342226735670654635508695465744950351
```

```mathematica
In[8]:= Det[{{1, 2}, {2, 4}}]  (* a singular matrix has determinant exactly 0 *)
In[9]:= Det[{{1.5, 2}, {3, 5}}]  (* one machine number makes the computation a machine LU factorisation *)
In[10]:= Det[{{Sqrt[2], 1}, {1, Sqrt[2]}}]  (* algebraic entries are computed exactly in their number field *)
In[11]:= Det[{{1, 2}, {3, 4}}, Modulus -> 5]  (* the determinant -2, reduced modulo 5 *)
In[12]:= Det[{{1/2, 1}, {3, 4}}, Modulus -> 5]  (* a rational entry is allowed when its denominator is invertible modulo 5 *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Modulus` | `0` | `0` is the ordinary determinant. An integer `p >= 2` gives the determinant modulo `p`, in `0 .. p-1`; `p` may be composite and as large as `2^63 - 1`. The entries must be integers, or rationals whose denominator is invertible modulo `p`. A negative modulus or a symbolic entry leaves the call unevaluated. |

### Notes

- The argument must be a square matrix; anything else gives `Det::matsq` and stays unevaluated.
- For a diagonal or triangular matrix the determinant is the product of the diagonal entries. A matrix with exactly dependent rows gives exactly 0.
- Integer, rational and algebraic matrices give exact answers in polynomial time. A matrix of polynomials gives the expanded polynomial; apply `Factor` to see the structure, as for the Vandermonde matrix above. When an entry has a sum in a denominator the cofactor form is kept.
- See also `Inverse`, `LinearSolve`, `MatrixRank` and `Permanent`.
