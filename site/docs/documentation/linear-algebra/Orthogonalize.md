# Orthogonalize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Orthogonalize[{v1, v2, ...}]`**

gives an orthonormal basis found by Gram-Schmidt orthogonalisation of the vi under u . Conjugate\[v\]; a vector dependent on the earlier ones becomes a zero vector.

**`Orthogonalize[{e1, e2, ...}, f]`**

uses the inner product f\[u, v\] (the ei need not be vectors).

<details>
<summary>Notes</summary>

Options: Method -\> Automatic | "GramSchmidt" | "ModifiedGramSchmidt" | "Householder" | "Reorthogonalization" (the method shapes a machine-number computation; exact, symbolic and arbitrary-precision input give the classical exact form); Tolerance -\> t makes a residual shorter than t times its vector a zero vector.  Messages: ::orbop, ::ornhip, ::ornhsl, ::ornfa, ::ornt, ::orwdt.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Orthogonalize[{{1, I}, {2, 3}}]
Out[1]= {{1/Sqrt[2], I/Sqrt[2]}, {(2 + 3*I)/Sqrt[26], (3 - 2*I)/Sqrt[26]}}

In[2]:= Orthogonalize[{{1, 2}, {3, 4}, {5, 6}}]
Out[2]= {{1/Sqrt[5], 2/Sqrt[5]}, {2/Sqrt[5], -1/Sqrt[5]}, {0, 0}}
```

### Applications (7)

Gram–Schmidt with exact radicals

```mathematica
In[3]:= Orthogonalize[{{1, 0, 1}, {1, 1, 0}}]
Out[3]= {{1/Sqrt[2], 0, 1/Sqrt[2]}, {1/Sqrt[6], Sqrt[2/3], -1/Sqrt[6]}}
```

A rational orthonormal basis

```mathematica
In[4]:= Orthogonalize[{{3, 4}, {1, 0}}]
Out[4]= {{3/5, 4/5}, {4/5, -3/5}}
```

A dependent vector becomes a zero vector; outputs match inputs one for one

```mathematica
In[5]:= Orthogonalize[{{1, 2}, {2, 4}, {0, 1}}]
Out[5]= {{1/Sqrt[5], 2/Sqrt[5]}, {0, 0}, {-2/Sqrt[5], 1/Sqrt[5]}}
```

A custom inner product: normalized Legendre polynomials

```mathematica
In[6]:= Orthogonalize[{1, x, x^2}, Integrate[#1 #2, {x, -1, 1}] &]
Out[6]= {1/Sqrt[2], Sqrt[3/2] x, 3/2 Sqrt[5/2] (-1/3 + x^2)}
```

Symbolic entries use the Hermitian inner product

```mathematica
In[7]:= Orthogonalize[{{a, b}, {c, d}}][[1]]
Out[7]= {a/Sqrt[Abs[a]^2 + Abs[b]^2], b/Sqrt[Abs[a]^2 + Abs[b]^2]}
```

Machine input: modified Gram–Schmidt with reorthogonalization

```mathematica
In[8]:= q = Orthogonalize[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]]; Norm[q . Transpose[q] - IdentityMatrix[3]] < 10^-12
Out[8]= True
```

The Householder method

```mathematica
In[9]:= q2 = Orthogonalize[N[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}], Method -> "Householder"]; Norm[q2 . Transpose[q2] - IdentityMatrix[3]] < 10^-12
Out[9]= True
```

## Implementation notes

**Algorithm.** `builtin_orthogonalize` → `orth_run` parses the vector list, an optional inner product `f`, `Method` (`Automatic`, `"GramSchmidt"`, `"ModifiedGramSchmidt"`, `"Householder"`, `"Reorthogonalization"`) and `Tolerance`. Machine vectors under the default inner product go to `orth_machine`. `om_gram_schmidt` provides classical GS, modified GS, and modified GS with one full reorthogonalisation pass (the `Automatic` and `"Reorthogonalization"` choice). `om_householder` uses LAPACK `geqrf` + `orgqr`. A residual whose norm (`om_norm`) is below `tol * Norm[v_k]` becomes a zero vector. Exact, symbolic, MPFR input, or any user `f`, goes to `orth_generic`. It uses the classical formula `w_k = v_k − Σ_j (<v_k, w_j>/<w_j, w_j>) w_j`, `e_k = w_k / Sqrt[<w_k, w_k>]`, with the inner product `og_ip` (`u . Conjugate[v]` by default, else `f[u, v]`). `og_is_zero` decides dependence, and `og_primitive` keeps Gaussian-rational intermediates small.

**Data structures.** The machine path keeps a row-major `double` buffer of the `k` input vectors and writes the `k` outputs in place of a second buffer (interleaved for complex). `la_orthogonalize_machine` is the one helper behind List, packed, `NDArray` and `Compile[]`. The generic path keeps the orthogonal `w_j` and their squared norms as `Expr`s.

**Complexity / limits.** `O(k^2 n)` for `k` vectors of length `n`, about twice that with reorthogonalisation. There are always as many outputs as inputs, and a dependent vector gives a zero vector. `Method` affects only the machine computation: exact and symbolic input always take the classical form.

- `Protected`. Options `Method -> Automatic | "GramSchmidt" |
  "ModifiedGramSchmidt" | "Householder" | "Reorthogonalization"` and
  `Tolerance -> Automatic | t` (a residual shorter than `t` times its vector
  becomes a zero vector: `Orthogonalize[{{1., 2.}, {3., 4.}}, Tolerance -> 0.5]`
  is `{{0.447…, 0.894…}, {0., 0.}}`).
- Exact, symbolic and arbitrary-precision input take the reference's classical
  form `w_k = v_k - Sum_j (<v_k, w_j>/<w_j, w_j>) w_j`, `e_k = w_k/Norm[w_k]`
  whatever the Method (as the reference does: Householder on an exact matrix
  gives the Gram–Schmidt answer). An exact residual with (Gaussian) rational
  entries is scaled to a primitive integer vector before normalising, giving
  `(2 + 3 I)/Sqrt[26]` as in the reference. Mathilda's arithmetic does not
  merge `13/(14 Sqrt[13/14])`-type products, so some radicals print in an
  equivalent but different form (`13/Sqrt[182]` for the reference's
  `Sqrt[13/14]`).
- Machine numbers (default inner product): raw-double kernels — classical GS,
  modified GS, MGS with a full second pass (`Automatic`,
  `"Reorthogonalization"`), or Householder (LAPACK `geqrf` + `orgqr`, answer
  signs as LAPACK gives them). Default tolerance `64 max(k, n) $MachineEpsilon`;
  at arbitrary precision about `2^(8 - bits)`.
- Messages: `::orbop` (bad Method), `::ornhip` (Householder with a user inner
  product), `::ornhsl` (Householder on a dependent set), `::ornfa` (an inner
  product that does not return a number or symbol), `::ornt` (ragged first
  argument), `::orwdt` (an element unusable with Dot).
- **Compile**: `Orthogonalize[m]` lowers for `_Real` / `_Complex` rank-2
  operands (the Automatic machine kernel; List, packed, `NDArray` and
  `Compile[]` agree bit for bit). A user inner product or options run in the
  interpreter.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Automatic](../../expression-information/Automatic/), [NDArray](../../linear-algebra/NDArray/)

- Å. Björck, Numerics of Gram–Schmidt orthogonalization, *Linear Algebra Appl.* 197–198 (1994) 297–316.
- Source: [`src/linalg/orthogonalize.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/orthogonalize.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_orthogonalize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_orthogonalize.c)

## Notes & additional examples

### Notes

- Gram–Schmidt orthonormalization under `u . Conjugate[v]`, or under a supplied inner product `f[u, v]`. With a supplied `f`, the elements need not be vectors.
- There are as many outputs as inputs. A vector dependent on earlier ones becomes a zero vector.
- `Method` (`"GramSchmidt"`, `"ModifiedGramSchmidt"`, `"Householder"`, `"Reorthogonalization"`) and `Tolerance` only affect machine input. Exact and symbolic input always takes the classical formula.
- Machine input runs one kernel for List, packed, `NDArray` and `Compile[]`. Attributes: `Protected`.
