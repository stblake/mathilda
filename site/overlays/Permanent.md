### Worked examples

```mathematica
In[1]:= Permanent[{{a, b}, {c, d}}]  (* Like a determinant without the minus signs *)
In[2]:= Permanent[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]
In[3]:= Permanent[{{1.5, 2}, {0.5, 1}}]
In[4]:= Permanent[ConstantArray[1, {6, 6}]] == 6!
In[5]:= Permanent[Table[If[i == j, 0, 1], {i, 6}, {j, 6}]]  (* Permutations of 6 objects without a fixed point *)
In[6]:= Permanent[{{1, 1, 0, 0}, {1, 1, 1, 0}, {0, 1, 1, 1}, {0, 0, 1, 1}}]  (* Ways to assign four people to jobs they can do *)
In[7]:= Table[Permanent[Table[If[Abs[i - j] <= 1, 1, 0], {i, n}, {j, n}]], {n, 1, 8}]  (* Band matrices of ones give Fibonacci numbers *)
In[8]:= Permanent[{{1/2, 1/3}, {1/4, 1/5}}]
In[9]:= Permanent[{{1, 2}, {3, 4}}, Modulus -> 7]  (* 10 mod 7 *)
In[10]:= Table[Permanent[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}, Method -> m], {m, {"Glynn", "Ryser", "MixedCoefficient", "MemoizedExpansion"}}]  (* The method does not change an exact result *)
In[11]:= Permanent[{{x, 1}, {1, x}}, Method -> "MemoizedExpansion"]
In[12]:= Permanent[IdentityMatrix[100]]  (* A sparse matrix may be large *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | the algorithm, see below |
| `Modulus` | `0` | with an integer `m >= 2`, the result modulo `m`; `0` means no reduction |

The values of `Method`:

- `Automatic` uses `"MemoizedExpansion"` for symbolic entries and up to size 3. A dense numeric matrix uses `"Glynn"`, or `"Ryser"` for an even modulus. A matrix with fewer than half of its entries nonzero tries `"MixedCoefficient"` first and falls back when that grows too large.
- `"MemoizedExpansion"` expands along the rows and remembers the value for each set of columns. Good for symbolic and sparse matrices; no subtractions.
- `"MixedCoefficient"` builds up the products row by row, one value for each set of columns used. Good for sparse and band matrices.
- `"Ryser"` is inclusion and exclusion over the sets of columns.
- `"Glynn"` is a sum over vectors of signs, with half as many terms as `"Ryser"`. It divides by a power of 2, so `"Ryser"` takes its place for an even modulus.

### Notes

- The permanent is the sum over all permutations `p` of the products `m[[1, p(1)]] ... m[[n, p(n)]]`. Unlike `Det` it has no fast algorithm: the work about doubles with each row of a dense matrix.
- The permanent of a 0-1 matrix counts the perfect matchings of a bipartite graph.
- A matrix that is not square gives the message `Permanent::matsq`.
- See also `Det`, `Minors`, `Permutations`.
