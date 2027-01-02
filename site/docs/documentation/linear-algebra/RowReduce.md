# RowReduce

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RowReduce[m]`**

gives the row-reduced form of the matrix m.

**`RowReduce[m, Method -> "<name>"]`**

runs a specific elimination algorithm.  Accepted method names: "Automatic"                 — alias for "DivisionFreeRowReduction" (default) "DivisionFreeRowReduction"  — Bareiss-like fraction-free Gauss-Jordan "OneStepRowReduction"       — classical Gauss-Jordan with division per pivot "CofactorExpansion"         — identity-if-invertible via Laplace cofactor Det\[m\] (singular / rectangular m falls back to "DivisionFreeRowReduction")

**`RowReduce[m, ZeroTest -> f]`**

uses the predicate f to decide when an entry is zero during the reduction (an entry is zero iff f\[entry\] is True).  Both a body such as (RootReduce\[Together\[#\]\] === 0 &) and a predicate head such as PossibleZeroQ are accepted; use it to catch algebraic zeros a structural test would miss.  May be combined with Method.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= RowReduce[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]
Out[1]= {{1, 0, -1}, {0, 1, 2}, {0, 0, 0}}

In[2]:= RowReduce[{{a, b, c}, {d, e, f}, {a+d, b+e, c+f}}]
Out[2]= {{1, 0, (c e)/(-b d + a e) - (b f)/(-b d + a e)}, {0, 1, -(c d)/(-b d + a e) + (a f)/(-b d + a e)}, {0, 0, 0}}
```

### Scope (1)

```mathematica
In[3]:= RowReduce[{{1., 2, 3}, {4, 5, 6}, {7, 8, 9}}]
Out[3]= {{1.0, 0.0, -1.0}, {0.0, 1.0, 2.0}, {0.0, 0.0, 0.0}}
```

### Options (2)

```mathematica
In[4]:= RowReduce[{{2, 1, 0}, {0, 3, 1}, {1, 0, 2}}, Method -> "CofactorExpansion"]
Out[4]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}

In[5]:= RowReduce[{{a, b}, {c, d}}, Method -> "OneStepRowReduction"]
Out[5]= {{1, 0}, {0, 1}}
```

### Applications (5)

```mathematica
In[6]:= RowReduce[{{1, 2}, {3, 4}}]
Out[6]= {{1, 0}, {0, 1}}

In[7]:= RowReduce[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}]
Out[7]= {{1, 0, -1}, {0, 1, 2}, {0, 0, 0}}

In[8]:= RowReduce[{{1, 1, 1, 1}, {1, 2, 4, 8}, {1, 3, 9, 27}, {1, 4, 16, 64}}]
Out[8]= {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}

In[9]:= RowReduce[{{2, 1, -1, 8}, {-3, -1, 2, -11}, {-2, 1, 2, -3}}]
Out[9]= {{1, 0, 0, 2}, {0, 1, 0, 3}, {0, 0, 1, -1}}

In[10]:= RowReduce[{{a, b}, {c, d}}]
Out[10]= {{1, 0}, {0, 1}}
```

## Options & behaviour

### RowReduce of an inexact matrix
A machine or MPFR matrix (real or complex) is reduced by a tolerance-aware
Gauss-Jordan with partial pivoting (`src/linalg/rref_numeric.c`): a candidate
pivot counts as zero when `|p| <= max(r, c) eps max|a_ij|` for a machine matrix
-- the reference's own rule, probed on `diag(1, e)` of orders 2, 3 and 6 -- and
64 times that at arbitrary precision. A machine matrix answers in machine
reals throughout (`1.` at the pivots, `0.` elsewhere, one head, so the result
packs); an MPFR matrix has the reference's exact `1` at the pivots and exact
`0` below and above them and in the zero rows. A machine pivot below
`10^6 eps max|a_ij|` warns `RowReduce::luc`. A singular 30-digit matrix used to
row-reduce to the identity (the `10^-30` residue taken as a pivot) or to
`Overflow[]` entries.

- `Options[RowReduce]` is `{Method -> Automatic, Modulus -> 0, Tolerance -> Automatic, ZeroTest -> Automatic}`; an unknown option is `RowReduce::optx`; an explicit numeric `Tolerance` is not implemented (unevaluated).

## Algorithm

matsol.c

Method-aware dispatcher for `RowReduce[m]` and `LinearSolve[m, b]`.

Both builtins accept an optional `Method -> "<name>"` argument (RowReduce as arg 2, LinearSolve as arg 3) and route to one of three explicit algorithms:

```text
  "Automatic"                  -- alias for "DivisionFreeRowReduction"
  "DivisionFreeRowReduction"   -- Bareiss-like fraction-free Gauss-Jordan
  "OneStepRowReduction"        -- classical Gauss-Jordan, one division per
                                  pivot per element of the pivot row
  "CofactorExpansion"          -- LinearSolve: Cramer's rule via Laplace
                                  cofactor expansion;
                                  RowReduce: identity-if-invertible (for a
                                  non-singular square matrix) with fallback
                                  to DivisionFreeRowReduction on
                                  singular / rectangular / empty input.
```

The DivisionFreeRowReduction workers are direct lifts of the previous bodies of `builtin_rowreduce` and `builtin_linearsolve` in src/linalg.c, so existing behaviour is preserved bit-for-bit when the user does not supply a Method option.

Algorithm choice for the four supported matrix families:

```text
  - Machine precision (Real)            -> OneStep is fastest; DivFree fine.
  - Bignum integer                      -> DivFree avoids GCD blow-up.
  - MPFR / arbitrary precision          -> Same as machine precision.
  - Symbolic                            -> DivFree avoids algebraic growth;
                                           CofactorExpansion gives the
                                           textbook Cramer form for small n.
```

## Implementation notes

**Algorithm.** `builtin_rowreduce` reduces `m` to reduced row-echelon form, dispatching on an optional `Method` option (`matsol_parse_method_option`):

- **`DivisionFreeRowReduction`** (the default / `Automatic`): `rowreduce_divfree`, a Bareiss-like fraction-free Gauss-Jordan. Per pivot column it picks the first structurally non-zero pivot (`is_zero_poly`), eliminates every other row with the Bareiss update `M[i,j] ← (pivot·M[i,j] − M[i,c]·M[r,j]) / P` where `P` is the previous pivot and the division is exact (`exact_div_wrapper`), keeping all intermediates polynomial/integer with no GCD blow-up. A final pass scales each pivot row to a leading 1, reducing each entry by its `PolynomialGCD` with the leading coefficient and `expand`-ing.
- **`OneStepRowReduction`**: `rowreduce_onestep`, textbook Gauss-Jordan — normalise the pivot row by dividing by the pivot (`matsol_div_entry`, which prefers exact division and canonicalises with `Together`), then subtract multiples from every other row. Result is already RREF.
- **`CofactorExpansion`**: `rowreduce_cofactor` returns identity-if-invertible for a non-singular square matrix, otherwise warns (`RowReduce::cofnsq`) and falls back to the fraction-free path.

**Data structures.** A flat row-major `Expr**` of size `m·n`; all arithmetic (`Times`, `Plus`, `Power`, `PolynomialGCD`, `Together`) is driven through the evaluator via `eval_and_free`, so integer, rational, complex, and free-symbolic matrices share one code path. Pivot detection is purely structural (`is_zero_poly`), so a `Real` cancellation of magnitude ~1e-18 is not treated as zero. Bad `Method` values emit `RowReduce::method` and leave the call unevaluated.

- `Protected`.
- Uses fraction-free division logic to perform exact algorithmic reduction across numerical, rational, and symbolics expressions natively avoiding division errors.
- **FLINT acceleration** (when built with FLINT): an all-integer/rational matrix is reduced exactly via `fmpq_mat_rref`; the reduced row echelon form is unique so it matches the classical result, computed in polynomial time. Symbolic matrices fall through. Exposed directly as `` FLINT`RowReduce `` (see the FLINT` context section in *Structural Manipulation*).
- Lives in `src/linalg/linsolve.c`; the helper primitives (Laplace cofactor determinant, exact polynomial division, tensor flatten / dimensions) are exposed from `src/linalg/util.c` and `src/linalg/det.c`.
- Accepts an optional `Method -> "<name>"` argument:
  - `Method -> Automatic` or `Method -> "Automatic"` (default) — alias for `"DivisionFreeRowReduction"`.
  - `Method -> "DivisionFreeRowReduction"` — Bareiss-like fraction-free Gauss-Jordan. Best for exact integer / rational / symbolic input — never produces a denominator larger than necessary.
    When every entry is a rational function over Q of symbols, with radicals allowed, the elimination runs natively on FLINT `fmpz_mpoly` (`flint_mpoly_mat_rref`, src/poly/flint_bridge.c, since v0.6108). The entries' field is first mapped onto a purely transcendental one:
    - a radical of a symbol, `s^(p/q)`, makes `s` stand for its own m-th root;
    - a radical of a compound base `B`, such as `Sqrt[(a - 1) b^2 + c]`, becomes a fresh generator `g`, with a variable `v` in which `B` is linear eliminated: `B = kappa v + B0` gives `v = (g^m - B0)/kappa`.

    Rows are cleared to `Z[t]`, the fraction-free Gauss-Jordan runs with exact `fmpz_mpoly` divisions, and the pivot rows are normalised in lowest terms and mapped back. Radicals of numbers (`Sqrt[2]`), numeric-constant symbols (`Pi`), and a compound base linear in no variable (`Sqrt[a^2 + b^2]`) are not free generators; those matrices take the expression-level path below. On a 17 x 6 parametric ansatz system that path did not finish; the native one takes 1 s.
    Its exact divisions (`exact_div_wrapper`, src/linalg/util.c, shared with `LinearSolve`, `NullSpace`, `MatrixRank` and `Inverse`) work over radical entries: when plain exact division fails, each radical base `B` with exponent denominator `m` is rewritten as `g^m` (the substitution `Together` and `Cancel` use), so `c`, `Sqrt[c]` and `c^(3/2)` become powers of one generator. The division then runs in a free polynomial ring and maps back; the quotient is checked in the original ring. Entries with `AlgebraicNumber` coefficients, or with a radical of a constant (`Sqrt[2]`), keep the old path: neither is a free generator (`g = Sqrt[2]` still satisfies `g^2 = 2`, which the free ring forgets). Before v0.6107 they were three independent variables, so a quotient such as `c^2/Sqrt[c]` was missed, and the unreduced fraction left in its place defeated the pivot zero tests. A consistent system over `Q(a, b, c)(Sqrt[c])` then reduced as inconsistent.
  - `Method -> "OneStepRowReduction"` — classical Gauss-Jordan with one division per pivot per element. Each entry is canonicalised via `Together` so symbolic cancellations are still detected. Fast on numeric matrices.
  - `Method -> "CofactorExpansion"` — for a non-singular square matrix, returns the identity (verified via `Det[m] != 0` computed by Laplace cofactor expansion). On singular or rectangular input, falls back to `"DivisionFreeRowReduction"` and emits `RowReduce::cofnsq`.
- `ZeroTest -> f` supplies a predicate deciding when an entry is zero during the reduction (zero iff `f[entry]` is `True`). Both a body such as `(RootReduce[Together[#]] === 0 &)` and a predicate head such as `PossibleZeroQ` are accepted. With a `ZeroTest`, an exact Gauss-Jordan RREF consults the predicate at every pivot (a structural RREF would pivot on an algebraic zero the predicate rejects) and keeps entries canonical via `Together`. Shares the machinery with `NullSpace` (`matsol_rref_with_zerotest`); `Method` and `ZeroTest` may be combined.
- Unknown method names emit `RowReduce::method` and the call remains unevaluated.
- The pivot 1s of a machine-real matrix are Reals, even where a pivot row
  divides to exactly 1: `RowReduce[{{1., 2., 1.}, {2., 4., 2.}}]` is
  `{{1., 2., 1.}, {0., 0., 0.}}`.

**Attributes:** `Protected`.

## References

**See also:** [PseudoInverse](../../linear-algebra/PseudoInverse/), [NullSpace](../../linear-algebra/NullSpace/), [LinearSolve](../../linear-algebra/LinearSolve/), [Inverse](../../linear-algebra/Inverse/), [GoldenRatio](../../mathematical-constants/GoldenRatio/), [Degree](../../mathematical-constants/Degree/), [MatrixRank](../../linear-algebra/MatrixRank/), [Protected](../../expression-information/Protected/)

- E. H. Bareiss, "Sylvester's Identity and Multistep Integer-Preserving Gaussian Elimination", Math. Comp. 22 (1968).
- Source: [`src/linalg/linsolve.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/linsolve.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_eigen.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eigen.c)
- Tests: [`tests/test_flint_bridge.c`](https://github.com/stblake/mathilda/blob/main/tests/test_flint_bridge.c)
- Tests: [`tests/test_linalg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg.c)

## Notes & additional examples

### Notes

`RowReduce[m]` returns the reduced row-echelon form of `m`. The default method is
a Bareiss-like fraction-free Gauss-Jordan elimination (`"DivisionFreeRowReduction"`),
which avoids intermediate-coefficient swell; pass `Method -> "OneStepRowReduction"`
for classical division-per-pivot, or `Method -> "CofactorExpansion"` to certify
invertibility via the determinant. The pivot columns of the result identify a basis
for the row space, and a zero bottom row (as in the 3x3 magic-style example) signals
linear dependence.
