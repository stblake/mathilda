# CoefficientArrays

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CoefficientArrays[polys, vars]`**

gives the coefficient arrays of the polynomial system polys in the variables vars, grouped by total degree: element d + 1 holds every degree-d coefficient, so {b, m} = CoefficientArrays\[eqs, vars\] is the constant vector and coefficient matrix of a linear system. A degree-d coefficient sits at the index tuple naming its variables in non-decreasing order, every other permutation being 0; a list of polynomials carries the equation index as the leading axis. CoefficientArrays\[poly, vars\] treats a non-List first argument as a single polynomial. Option Modulus -\> p reduces the coefficients. Each array is a SparseArray (background 0); the constant term of a single polynomial is a scalar.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= CoefficientArrays[{x + 2 y - 1, 3 x - y}, {x, y}]
Out[1]= {SparseArray[<1>, {2}], SparseArray[<4>, {2, 2}]}

In[2]:= Normal[%]
Out[2]= Out[-1]

In[3]:= CoefficientArrays[x y + c y^2 + a x, {x, y}] // Normal
Out[3]= {0, {a, 0}, {{0, 1}, {0, c}}}
```

### Applications (2)

{constant vector, coefficient matrix}

```mathematica
In[4]:= CoefficientArrays[{x + 2 y - 3, 3 x - y + 1}, {x, y}]
Out[4]= {SparseArray[<2>, {2}], SparseArray[<4>, {2, 2}]}
```

Grouped by degree: {const, {linear}, {{quadratic}}}

```mathematica
In[5]:= CoefficientArrays[1 + 2 x + 3 x^2, x]
Out[5]= {1, SparseArray[<1>, {1}], SparseArray[<1>, {1, 1}]}
```

## Implementation notes

**Algorithm.** `builtin_coefficientarrays` (`src/poly/monomials.c`) decomposes each
polynomial into `(exponent-vector, coefficient)` terms (the shared monomial front end also
used by `MonomialList`/`CoefficientRules`), reduces coefficients modulo an optional
`Modulus -> m`, finds the maximum total degree `D`, and lays the terms into `D + 1` nested
**dense** arrays grouped by total degree: result element `d + 1` holds every degree-`d`
coefficient. A degree-`d` coefficient sits at the rank-`d` index tuple naming its variables
in non-decreasing order, every other permutation of that tuple being `0`. So `{b, m} =
CoefficientArrays[eqs, vars]` is the constant vector `b` and the coefficient matrix `m` of a
linear system. A `List` first argument is treated as a **system** — the equation index
becomes the leading axis, raising each array's rank by one and forcing one shared column
order across equations; a non-`List` argument is a single polynomial with no leading axis.

**Data structures.** The arrays are built as nested dense `List`s of `Expr` (zero-filled by
`ca_make_zero`, then overwritten by `ca_set` at a computed multi-index), not `SparseArray`
objects — `Normal` is the identity on them. Any visible `NDArray`/packed-`List` argument is
unpacked first, since this head is not on the `AWARE` list.

**Complexity / limits.** The dense layout costs `O(nvars^d)` entries at degree `d`, so a
high degree in many variables blows up; the routine guards this with a `CoefficientArrays
::dense` message (routed through `mth_message`) and declines when the dense result would
exceed its entry cap. `FromCoefficientRules` is the structural inverse of the
`CoefficientRules` form rather than of these arrays.

- `Protected`. `vars` may be `All` or omitted (then `Variables` of the whole input).
- Element `d + 1` holds every degree-`d` coefficient at the index tuple naming its
  variables in non-decreasing order (upper-triangular, not symmetric); a system
  carries the equation index as the leading axis, so `{b, m} = CoefficientArrays[eqs, vars]`
  is the constant vector and the coefficient matrix of a linear system.
- **Equations** `lhs == rhs` are read as the polynomial `lhs - rhs` (v0.6144), so
  for `eqns = {2 x + 3 y + 4 z == 5, ...}`, `{b, m} = CoefficientArrays[eqns, {x, y, z}]`
  gives `b = {-5, ...}` and `LinearSolve[m, -b]` solves the system. Any other
  relation (`x < 2`, `x != 1`) is `CoefficientArrays::poly` and stays unevaluated.
- **Every array element is a `SparseArray`** with background `0`;
  the constant term of a single polynomial is a scalar. Storage follows the number of
  terms, not `k^d`. `Normal` gives the dense arrays; `Part`, `Dot`, `Map`, `Transpose`
  and the linear-algebra heads accept the result (v0.586).
- An element of rank above 32 (degree 33 or more) has no SparseArray and is a dense
  nested List; a dense total over 2·10⁷ entries is declined with `CoefficientArrays::dense`.
- `Modulus -> p` reduces the coefficients (a Mathilda extension).
- With no variables (`CoefficientArrays[p, {}]`, or a constant input) the answer is the
  degree-0 element alone: `CoefficientArrays[0, {}]` is `{0}`, a system gives `{SparseArray[...]}`
  (v0.6141, #120).

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [All](../../expression-information/All/), [Variables](../../algebra/Variables/), [SparseArray](../../data-structures/SparseArray/), [Normal](../../data-structures/Normal/), [Part](../../data-structures/Part/), [Dot](../../linear-algebra/Dot/), [Map](../../data-structures/Map/)

- Source: [`src/poly/monomials.c`](https://github.com/stblake/mathilda/blob/main/src/poly/monomials.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_coefficient_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_coefficient_rules.c)
- Tests: [`tests/test_issues_120_121.c`](https://github.com/stblake/mathilda/blob/main/tests/test_issues_120_121.c)
- Tests: [`tests/test_nasser_2026_11.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nasser_2026_11.c)

## Notes & additional examples

### Notes

`CoefficientArrays[polys, vars]` returns the coefficient arrays of a polynomial system,
grouped by total degree: element `d + 1` holds every degree-`d` coefficient, with a
degree-`d` coefficient placed at the index tuple naming its variables in non-decreasing
order. For a linear system this means `{b, m} = CoefficientArrays[eqs, vars]` gives the
constant vector `b` and coefficient matrix `m` directly — the first example returns
`{{-3, 1}, {{1, 2}, {3, -1}}}`.

A `List` of polynomials is a system, carrying the equation index as the leading axis; a
single polynomial (second example) carries no leading axis, so its degree-`d` slice is a
rank-`d` array. The arrays are dense `List`s, not `SparseArray` objects, and `Modulus -> p`
reduces the coefficients. A high degree in many variables makes the dense result explode and
is declined with a `CoefficientArrays::dense` message.
