---
source: src/linalg/projection.c
---
**Algorithm.** `builtin_projection` evaluates `Projection[u, v] = ((u . Conjugate[v]) / (v . Conjugate[v])) v`, or `f[u, v] / f[v, v] v` with an inner product `f`. Two machine vectors go to `projection_machine`, which loads both through `na_load_vector` and calls `la_projection_machine`. That routine accumulates `<u, v>` and `<v, v>` in one pass (real, or interleaved complex with the conjugate written out) and scales `v`. A zero `v` gives the zero vector. Exact, symbolic and MPFR entries go through the formula in the evaluator, so they keep their exactness or precision. Vectors of different lengths give `::prnv` and the call stays unevaluated. A sparse `v` gives a SparseArray.

**Data structures.** Two `double` buffers in, one out. The result is built as a packed vector in the presentation of the inputs. `ndla_projection` (the `NDArray` surface) and the `Compile[]` `ND_FN2S` row call the same `la_projection_machine`.

**Complexity / limits.** `O(n)`: two dot products and one scaling. There is no special handling for very large or very small `v` beyond IEEE arithmetic.
