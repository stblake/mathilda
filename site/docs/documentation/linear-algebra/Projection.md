# Projection

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Projection[u, v]`**

gives the projection of the vector u onto v, (u . Conjugate\[v\]) / (v . Conjugate\[v\]) v.

**`Projection[u, v, f]`**

uses the inner product f: f\[u, v\] / f\[v, v\] v.

<details>
<summary>Notes</summary>

A zero v gives the zero vector; vectors of different lengths give Projection::prnv. Exact, symbolic, machine and arbitrary-precision entries are kept as such; a SparseArray v gives a SparseArray.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The component of the first vector along the second

```mathematica
In[1]:= Projection[{1, 2, 3}, {1, 0, 1}]
Out[1]= {2, 0, 2}
```

Symbolic entries

```mathematica
In[2]:= Projection[{x, y}, {1, 1}]
Out[2]= {1/2 (x + y), 1/2 (x + y)}
```

Complex vectors use u . Conjugate[v]

```mathematica
In[3]:= Projection[{1, I}, {1, 1}]
Out[3]= {1/2 + 1/2*I, 1/2 + 1/2*I}
```

Machine vectors run one packed kernel

```mathematica
In[4]:= Projection[{1., 2., 3.}, {1., 0., 1.}]
Out[4]= {2.0, 0.0, 2.0}
```

Projecting onto the zero vector gives the zero vector

```mathematica
In[5]:= Projection[{1, 2}, {0, 0}]
Out[5]= {0, 0}
```

A custom inner product; a scale factor cancels

```mathematica
In[6]:= Projection[{1, 2, 3}, {1, 0, 1}, (2 #1 . #2) &]
Out[6]= {2, 0, 2}
```

Vectors of different lengths stay unevaluated

```mathematica
In[7]:= Projection[{1, 2}, {1, 2, 3}]
Out[7]= Projection[{1, 2}, {1, 2, 3}]
```

## Algorithm

```text
 Projection[u, v]     the projection of the vector u onto v,
                     ((u . Conjugate[v]) / (v . Conjugate[v])) v
Projection[u, v, f]  with the inner product f: f[u, v] / f[v, v] v
```

Reference semantics (probed): a zero v gives the zero vector; vectors of different length, or a vector beside a non-vector, give Projection::prnv and the call stays unevaluated; two symbols evaluate to the formal (y Conjugate[y] . x) / Conjugate[y] . y; a SparseArray v gives a SparseArray (the answer is a multiple of v), a SparseArray u beside a dense v a dense vector. Exact, symbolic and MPFR entries keep their exactness / precision through the generic formula.

Machine vectors (Lists, packed lists, NDArrays) take ONE kernel, la_projection_machine, from every surface -- the boxed List path, the packed and NDArray path (ndla_projection) and Compile (ND_FN2S row) -- so their answers agree bit for bit.

## Implementation notes

**Algorithm.** `builtin_projection` evaluates `Projection[u, v] = ((u . Conjugate[v]) / (v . Conjugate[v])) v`, or `f[u, v] / f[v, v] v` with an inner product `f`. Two machine vectors go to `projection_machine`, which loads both through `na_load_vector` and calls `la_projection_machine`. That routine accumulates `<u, v>` and `<v, v>` in one pass (real, or interleaved complex with the conjugate written out) and scales `v`. A zero `v` gives the zero vector. Exact, symbolic and MPFR entries go through the formula in the evaluator, so they keep their exactness or precision. Vectors of different lengths give `::prnv` and the call stays unevaluated. A sparse `v` gives a SparseArray.

**Data structures.** Two `double` buffers in, one out. The result is built as a packed vector in the presentation of the inputs. `ndla_projection` (the `NDArray` surface) and the `Compile[]` `ND_FN2S` row call the same `la_projection_machine`.

**Complexity / limits.** `O(n)`: two dot products and one scaling. There is no special handling for very large or very small `v` beyond IEEE arithmetic.

- `Protected`.
- A zero `v` gives the zero vector (`Projection[{1, 2}, {0, 0}]` is `{0, 0}`).
- Vectors of different lengths, or a vector beside a non-vector, give `Projection::prnv` and the call stays unevaluated. Two symbols give the formal `(y Conjugate[y] . x) / Conjugate[y] . y`, as in the reference.
- Exact and symbolic entries stay exact; MPFR entries keep their precision.
- Machine vectors take one kernel (`la_projection_machine`) on every surface: List, packed, NDArray (`ndla_projection`) and `Compile`, which lowers it at real and complex rank 1 (ND_FN2S row, `R2_VEC`). So `Compile[...][u, v] === Projection[u, v]`.
- SparseArray: a sparse `v` gives a SparseArray (the answer is a multiple of `v`); a sparse `u` beside a dense `v` gives a dense vector.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Compile](../../control-flow/Compile/)

- Source: [`src/linalg/projection.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/projection.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_projection_tensorproduct.c`](https://github.com/stblake/mathilda/blob/main/tests/test_projection_tensorproduct.c)

## Notes & additional examples

### Notes

- `Projection[u, v]` is `((u . Conjugate[v]) / (v . Conjugate[v])) v`. With a third argument `f`, it is `f[u, v] / f[v, v] v`.
- Projecting onto the zero vector gives the zero vector. Vectors of different lengths stay unevaluated (`Projection::prnv`).
- Machine vectors share one kernel across List, packed, `NDArray` and `Compile[]`. Exact entries stay exact. Attributes: `Protected`.
