# Det

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Det[m]`**

gives the determinant of the square matrix m.

<details>
<summary>Notes</summary>

Exact integer / rational inputs use FLINT (fmpq\_mat\_det); symbolic inputs use a memoised Laplace cofactor expansion, expanded unless an entry has a sum in a denominator; machine-precision Real / Complex inputs dispatch to LAPACK LU (dgetrf / zgetrf) and accumulate the pivot-signed product of diagonal entries; arbitrary-precision MPFR inputs run a Doolittle LU at the input precision.

</details>

## Examples (15)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Det[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]
Out[1]= 0

In[2]:= Det[{{1.7, 7.1, -2.7}, {2.2, 8.7, 3.2}, {3.2, -9.2, 1.2}}]
Out[2]= 251.572

In[3]:= Det[{{a, b, c}, {d, e, f}, {g, h, i}}]
Out[3]= -c e g + b f g + c d h - a f h - b d i + a e i
```

### Applications (12)

```mathematica
In[4]:= Det[{{1, 2}, {3, 4}}]
Out[4]= -2

In[5]:= Det[{{2, 0, 0}, {0, 3, 0}, {0, 0, 4}}]
Out[5]= 24

In[6]:= Det[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]
Out[6]= -3

In[7]:= Det[{{a, b}, {c, d}}]
Out[7]= -b c + a d

In[8]:= Det[{{1, 1, 1}, {a, b, c}, {a^2, b^2, c^2}}]
Out[8]= -a^2 b + a b^2 + a^2 c - b^2 c - a c^2 + b c^2

In[9]:= Det[Table[1/(i + j - 1), {i, 4}, {j, 4}]]
Out[9]= 1/6048000

In[10]:= Det[{{N[Pi, 40], 1}, {1, N[E, 40]}}]
Out[10]= 7.539734222673567065463550869546574495035
```

A singular matrix has determinant exactly 0

```mathematica
In[11]:= Det[{{1, 2}, {2, 4}}]
Out[11]= 0
```

One machine number makes the computation a machine LU factorisation

```mathematica
In[12]:= Det[{{1.5, 2}, {3, 5}}]
Out[12]= 1.5
```

Algebraic entries are computed exactly in their number field

```mathematica
In[13]:= Det[{{Sqrt[2], 1}, {1, Sqrt[2]}}]
Out[13]= 1
```

The determinant -2, reduced modulo 5

```mathematica
In[14]:= Det[{{1, 2}, {3, 4}}, Modulus -> 5]
Out[14]= 3
```

A rational entry is allowed when its denominator is invertible modulo 5

```mathematica
In[15]:= Det[{{1/2, 1}, {3, 4}}, Modulus -> 5]
Out[15]= 4
```

## Implementation notes

**Algorithm.** `builtin_det` picks the first method that fits the entries.

- `Modulus -> p`: `linalg_mod_det` checks every entry modulo `p`, takes the exact determinant and reduces it.
- Machine numbers: an `NDArray` or packed matrix goes to `ndla_det`, an LU factorisation; `nd_det_small_list` does the same in place for a small list.
- Integers and rationals: `flint_mat_det`, FLINT's exact `fmpq_mat_det`.
- Algebraic numbers such as `Sqrt[3]`, `I` or `Root` objects: `flint_qqbar_alg_mat_det`, Gaussian elimination over the number field they generate.
- Arbitrary precision reals and complexes: `mpfr_det_dispatch`, an LU factorisation.
- Polynomial entries: `linalg_det_mpoly`, FLINT multivariate arithmetic, giving the expanded determinant.
- Anything else: `laplace_det`, cofactor expansion along the rows, followed by `Expand` unless an entry has a sum in a denominator.

**Data structures.** The exact paths work on a flat row-major `Expr**` of `n*n` entries. `laplace_det` carries the list of remaining columns and, up to 32 columns, remembers each minor by the set of columns it keeps, so no minor is computed twice. `Cross` uses the same routine.

**Complexity / limits.** `O(n^3)` field operations for every numeric case. The symbolic cases are exponential: with the memo a dense `n` by `n` matrix costs about `n 2^n` products, and a zero entry skips its whole minor.

- `Protected`.
- Evaluates the determinant of a square matrix symbolically or numerically using Laplace expansion.
- **Symbolic matrices** (v0.6124) use cofactor expansion with each minor memoised by its column set, and the minor of an exact-zero entry is skipped. A dense n×n costs n·2ⁿ products instead of n!, and a sparse one far fewer. A 10×10 symbolic diagonal matrix went from 1.6 s to 41 µs. Answers are unchanged.
- **Expanded answer** (v0.6139). A symbolic determinant is returned expanded, as the reference returns it: `Det[{{a, b, c}, {d, e, f}, {g, h, k}}]` is `-(c e g) + b f g + ...` and `Det[{{a + b, c}, {d, e}}]` is `-(c d) + a e + b e`. A matrix with a sum in a denominator keeps the cofactor form. Expand would distribute every numerator over that denominator, and a 6×6 matrix of rational functions overflowed. Only `Det` itself expands; the adjugate in `Inverse` and `Cross` keep their forms.
- **Polynomial entries in FLINT** (2026-12-14). When every entry is a polynomial over Q in its atoms (`a[i, j]`, `x + 1`, `Subscript[b, i, j]`, `Sin[x]`, `Sqrt[y]`, `1/x`) and no entry has a sum in a denominator, the same memoised cofactor expansion runs in `fmpq_mpoly` over the atoms (`linalg_det_mpoly`, in `src/linalg/permanent.c`, sharing Permanent's machinery), and the expanded answer is built in canonical order and stamped when the atoms carry no rules (otherwise it is evaluated once, so `Sqrt[y]^2` still becomes `y` and UpValues fire). Previously the cofactor tree was expanded and its `n!` monomials were each evaluated. Generic `n x n`: `n = 8` 1.25 s -> 0.05 s, `n = 9` 2.9 s -> 0.6 s, `n = 10` over 40 s -> 7.8 s (3,628,800 terms; CPU on a loaded machine). The answer is unchanged (checked against the expanded `Signature` sum). The reference returns a dense symbolic determinant of size 5 and more *unexpanded*, as a cofactor expansion along the last row with expanded 4 x 4 minors (0.32 s at `n = 9`, 2.8 s at `n = 10`), and expands sparse or numeric-mixed ones; its rule is a heuristic that was not reproduced, so Mathilda keeps the expanded form throughout.
- Returns a warning `Det::matsq` if `m` is not a non-empty square matrix.
- **FLINT acceleration** (when built with FLINT): a matrix whose entries are all integer or rational is computed exactly via FLINT in polynomial time (`fmpq_mat_det` below 25×25; from 25×25 the rows are cleared of denominators and FLINT's divisor-accelerated multimodular `fmpz_mat_det_modular_accelerated` runs, which needs far fewer primes for the wide entries that clearing produces), avoiding the `O(n!)` Laplace expansion (e.g. a 12×12 Hilbert determinant is instant and exact). Symbolic matrices fall through to Laplace. The same kernel is exposed directly as `` FLINT`Det `` (see the FLINT` context section in *Structural Manipulation*).
- **Packed/NDArray fast path** (machine reals): the LU factorisation runs through LAPACK `dgetrf` / `zgetrf` (in-house partial-pivot `double` LU as fallback).
- **Small machine matrices** (order ≤ 8, real) are factored in-line by the
  partial-pivot LU, without LAPACK. The `Det::luc` test uses the exact
  infinity-norm condition number from the explicit inverse of the factors
  (n triangular solves), not `dgecon`'s estimate, with the same threshold. For
  these sizes the LAPACK set-up (and `dgecon`'s iterative estimate) was the
  whole cost: in the chaotic-billiard benchmark, which takes a 2×2 `Det` per
  candidate mirror, `Det` fell from 22% of the run to under 2%. An unpacked List of machine Reals is factored in place, without being packed first. The packed, List and `Compile[]` surfaces share the
  kernel, so they agree bit for bit.
- **Overflow/underflow → arbitrary precision**: the determinant is the product of the LU pivots, which can exceed the IEEE-double range even when the matrix is ordinary — a 200×200 `RandomReal[{-10,10}]` matrix has `|Det| ≈ 10^340`. Rather than return `inf` (or `0` from a mid-product underflow), the pivot product is re-accumulated in a 53-bit-mantissa MPFR value whose exponent range is effectively unbounded, so the answer is finite and correct to machine precision (`Det[RandomReal[{-10,10},{200,200}]]` returns a `≈ -1.08×10^340` real). A genuinely singular matrix still returns `0`.
- **Arbitrary-precision matrices**: a genuine MPFR matrix (precision > machine) uses an `O(n^3)` MPFR LU determinant (`mpfr_det_dispatch`) rather than the `O(n!)` Laplace expansion, which previously hung for `n ≳ 12`.
- A non-square machine-real matrix emits `Det::matsq` once and stays
  unevaluated. It used to run to `$RecursionLimit`: the buffer path declined,
  re-evaluated `Det` on the List, and the List was packed back onto the buffer
  path.

**Attributes:** `Protected`.

## References

**See also:** [SetOptions](../../assignment-and-rules/SetOptions/), [Protected](../../expression-information/Protected/), [Inverse](../../linear-algebra/Inverse/), [Cross](../../linear-algebra/Cross/), [Signature](../../lists-and-iteration/Signature/), [$RecursionLimit](../../control-flow/$RecursionLimit/)

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013 — Gaussian elimination and the LU view of the determinant.
- Source: [`src/linalg/det.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/det.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_characteristicpolynomial.c`](https://github.com/stblake/mathilda/blob/main/tests/test_characteristicpolynomial.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Modulus` | `0` | `0` is the ordinary determinant. An integer `p >= 2` gives the determinant modulo `p`, in `0 .. p-1`; `p` may be composite and as large as `2^63 - 1`. The entries must be integers, or rationals whose denominator is invertible modulo `p`. A negative modulus or a symbolic entry leaves the call unevaluated. |

### Notes

- The argument must be a square matrix; anything else gives `Det::matsq` and stays unevaluated.
- For a diagonal or triangular matrix the determinant is the product of the diagonal entries. A matrix with exactly dependent rows gives exactly 0.
- Integer, rational and algebraic matrices give exact answers in polynomial time. A matrix of polynomials gives the expanded polynomial; apply `Factor` to see the structure, as for the Vandermonde matrix above. When an entry has a sum in a denominator the cofactor form is kept.
- See also `Inverse`, `LinearSolve`, `MatrixRank` and `Permanent`.
