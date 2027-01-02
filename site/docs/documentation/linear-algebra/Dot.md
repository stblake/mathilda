# Dot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

a . b . c or Dot\[a, b, c\] contracts the last index of each argument with the first index of the next: matrix-matrix, matrix-vector, vector-vector, and general tensor inner products. Numeric machine-precision Real / Complex matrix-matrix dot dispatches to BLAS dgemm / zgemm when available; exact and symbolic inputs use the elementwise sum-of-products.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= {a, b, c} . {x, y, z}
Out[1]= a x + b y + c z

In[2]:= {{a, b}, {c, d}} . {x, y}
Out[2]= {a x + b y, c x + d y}

In[3]:= {{a, b}, {c, d}} . {{1, 2}, {3, 4}}
Out[3]= {{a + 3 b, 2 a + 4 b}, {c + 3 d, 2 c + 4 d}}
```

### Applications (4)

```mathematica
In[4]:= Dot[{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}]
Out[4]= {{19, 22}, {43, 50}}

In[5]:= {1, 2, 3} . {4, 5, 6}
Out[5]= 32

In[6]:= {{1, 2}, {3, 4}} . {5, 6}
Out[6]= {17, 39}

In[7]:= {{1, 2}, {3, 4}} . {{0, 1}, {1, 0}} . {{1, 2}, {3, 4}}
Out[7]= {{5, 8}, {13, 20}}
```

## Options & behaviour

### Dot: exact rational operands
Two operands of rank <= 2 whose entries are all integers or rationals are
multiplied as one FLINT `fmpq_mat_mul` (a common denominator, then a
multimodular integer product) instead of a `Times` and a `Plus` evaluated per
element; the first non-rational entry declines to the generic path.  The
21 x 101 by 101 x 21 normal matrix of a degree-20 polynomial fit took 154 ms
per element-wise and takes 2 ms.

### Dot: packed integer operands
Two int64 buffers (rank 1 or 2) are contracted without leaving machine words.
The largest partial sum is bounded as |a|max · |b|max · K, each maximum taken
as a branch-free OR of magnitudes, and the bound picks the loop:
- matrix · matrix below 2⁴⁸: BLAS on doubles. Every partial sum is an integer
  below 2⁵³, so the result is exact whatever order BLAS adds in
- below 2⁶³: an unchecked int64 loop. For matrix · vector, each row is bounded
  while it is still in L1 cache. Converting to doubles there would cost as much
  as the product, since every element is used once
- otherwise: the overflow-checked loop, which hands the first overflow to GMP.

The LWE batch `R . A` (256×512 by 512×512, entries below 2¹²) went from 96 ms
to 1.6 ms.

### Dot: numeric contagion
An operand mixing machine Reals and Complexes (the usual shape of a complex
factor), or exact numbers beside a machine Real, is packed for the BLAS path:
the product of two 166 x 166 such matrices takes 0.07 s (was 18 s).

- A ragged List operand (`{{1, 2}, {3}} . {1, 2}`) is `Dot::rect` ("Nonrectangular tensor encountered."), once per call; a non-List operand stays unevaluated silently.

## Implementation notes

**Algorithm.** `builtin_dot` left-folds a chain `Dot[a, b, c, …]` by repeatedly contracting adjacent operand pairs through the `dot2` helper until no further contraction is possible. `dot2` contracts the last axis of `a` with the first axis of `b`: it reads both tensor shapes (`get_tensor_dims`), checks the shared dimension `K` matches (else `Dot::dotsh`), flattens both into row-major `Expr**` arrays, and for each output cell `(r, s)` forms `Plus[Times[a_rk, b_ks] for k]`, reducing each `Times`/`Plus` with `eval_and_free` so entries simplify symbolically. The result shape is `dimsA[0..rankA-2] ++ dimsB[1..rankB-1]`, rebuilt into nested `List`s by `build_tensor`. This single routine covers vector·vector (scalar), matrix·vector, matrix·matrix, and higher-rank tensor contractions uniformly. `dot2` is also reused by `MatrixPower` and the eigen solver.

**Data structures.** Dense flat `Expr**` buffers `flatA`/`flatB`/`flatC` in row-major order; dimension vectors are fixed `int64_t[64]`. If only one operand remains it is returned directly; if nothing contracted, `NULL` is returned (leave unevaluated). `Dot` is a thin chain driver — the actual numeric/symbolic arithmetic is delegated to the evaluator's `Plus`/`Times`.

- `Flat`, `OneIdentity`, `Protected`.
- Contracts the last index in `a` with the first index in `b`.
- Applying `Dot` to a rank `n` tensor and a rank `m` tensor gives a rank `m+n-2` tensor.
- **Machine overflow / underflow** (v0.6595). A BLAS / buffer result with an
  entry outside the machine range, or a real inner product that is 0 or
  subnormal because some nonzero term underflowed, is recomputed on the exact
  Times/Plus path, which keeps it at machine precision in MPFR:
  `{1.*^308, 1.*^308} . {1.*^308, 1.*^308}` is `2.*10^616` (it was
  `Overflow[]`), `{1.*^-200} . {1.*^-200}` is `1.*10^-400` (it was `0.`). A zero
  from cancellation (`{1., -1.} . {1., 1.}`) stays `0.`.
- Scalar product of two vectors yields a scalar; the empty inner product
  `{} . {}` is the empty sum `0`.
- Product of a matrix and a vector yields a vector.
- Product of two matrices yields a matrix.
- When arguments are not lists, `Dot` remains unevaluated, and prints infix as
  `a . b` (OutputForm and InputForm; `FullForm` keeps `Dot[a, b]`), at the
  parser's precedence: `(a b) . c`, `(-a) . b`, `(1/2) . a`, `a^2 . b`,
  `(a . b)^2`, `a . b + c`.
- Gives an error message `Dot::dotsh` if the shapes of the inputs are not compatible.
- **Short machine vectors** (both operands plain Lists of machine Reals, the
  same length ≤ 16) are contracted by the packed path's own inner product
  (BLAS `ddot` under LAPACK, else the serial loop) on the elements copied to
  the stack, without first packing both into NDArrays. The answer therefore
  has the same bits as the packed one. For a 2-vector the packing was most of
  the call: 1.44 µs → 0.65 µs under load.
- **Arbitrary precision.** Vectors and matrices of MPFR numbers (one operand
  all MPFR, the other MPFR or exact numbers, zeros included) contract as fused dot
  products: each output element is one dot product of the operands' mantissas
  (FLINT's `arb_approx_dot`, else `mpfr_dot`), rounded once, with large
  products split over threads. The answer has the smaller operand precision,
  as `Times` / `Plus` give. A 256 x 256 matrix times a vector at 800 digits
  takes ~0.02 s (0.35 s through per-element `Times` / `Plus` in v0.6225).
  An exact zero in the other operand is an MPFR zero at its partner's
  precision (as `0 x` is), so `m . DiagonalMatrix[w]` of an MPFR `m` is the
  fused path too: 64 x 64 at 20 digits 7 ms, was 1.4 s through `Times` /
  `Plus`. An exact `Rational` with a BigInt numerator or denominator is
  converted correctly rounded (through `mpq`); it used to be read as NaN, so
  `v . x^Range[60]` with `LinearSolve`'s 1370-digit rational coefficients and
  an MPFR `x` was `Indeterminate`.
- **Compilable.** Over machine arrays `Dot` lowers inside `Compile[]` and
  auto-compilation: matrix shapes through a BLAS-first path (`A_NDFN2`), the
  `vector·vector` inner product to a scalar (`V_NDFN2`), real and complex.
  Together with `Inverse`, `LinearSolve`, `Cross`, `LeastSquares`, `Normalize`,
  `MatrixPower`, `PseudoInverse`, and `ConjugateTranspose` — see
  [packed-arrays.md](../packed-arrays/index.md).

**Attributes:** `Flat`, `OneIdentity`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [OneIdentity](../../expression-information/OneIdentity/), [Protected](../../expression-information/Protected/), [FullForm](../../expression-information/FullForm/), [Times](../../arithmetic/Times/), [Plus](../../arithmetic/Plus/), [Rational](../../arithmetic/Rational/), [LinearSolve](../../linear-algebra/LinearSolve/)

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013 — matrix and vector products.
- Source: [`src/linalg/dot.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/dot.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_eval_timestamps.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval_timestamps.c)
- Tests: [`tests/test_latticereduce.c`](https://github.com/stblake/mathilda/blob/main/tests/test_latticereduce.c)

## Notes & additional examples

### Notes

`Dot` contracts the last index of each argument with the first index of the next, so it covers matrix-matrix products, matrix-vector products, and the vector dot product (which yields a scalar) with a single operator. The infix `.` form is equivalent to `Dot[...]` and chains for products of three or more arrays. Exact and symbolic inputs use the elementwise sum of products; machine-precision Real and Complex matrix-matrix products dispatch to a BLAS `gemm` kernel when available.
