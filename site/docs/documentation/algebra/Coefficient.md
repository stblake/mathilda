# Coefficient

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Coefficient[expr, form]`**

gives the coefficient of form^1 in expr.  form is matched structurally against the bases of products in the expanded form of expr.

**`Coefficient[expr, form, n]`**

gives the coefficient of form^n.  n may be a non-negative integer or (for Laurent / Puiseux expressions) a rational.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Coefficient[(x+1)^3, x, 2]
Out[1]= 3

In[2]:= Coefficient[(x+y)^4, x y^3]
Out[2]= 4

In[3]:= Coefficient[x^s x, x^s]
Out[3]= x
```

### Applications (6)

```mathematica
In[4]:= Coefficient[x^2 + 3 x + 2, x]
Out[4]= 3

In[5]:= Coefficient[x^2 + 3 x + 2, x, 2]
Out[5]= 1

In[6]:= Coefficient[a x^2 + b x + c, x, 0]
Out[6]= c

In[7]:= Coefficient[3 x^2 y + 2 x y, x, 2]
Out[7]= 3 y

In[8]:= Coefficient[(1 + x)^50, x, 25]
Out[8]= 126410606437752

In[9]:= Coefficient[(a + b)^4, a^2 b^2]
Out[9]= 6
```

## Implementation notes

**Algorithm.** `builtin_coefficient` (in `src/poly/poly.c`) extracts the coefficient of `form^n` (default n = 1) from `expr`. It first runs `expr_expand` to a flat sum of monomials, then decomposes both the target `form` and each summand into base–exponent pairs via `decompose_to_bp`. The helper `get_k` computes the integer power at which the target's base(s) divide each term; terms with `k == n` contribute, with the matching base factors stripped out (`get_k` handles multi-factor monomial forms like `x y`). For `n == 0` the whole term is taken. Surviving residual factors are reassembled with `internal_times`/`internal_plus`.

**Data structures.** `BPList` — a list of `{base, exp}` pairs (initialised with `bp_init`, freed with `bp_free`) — is the core representation for both the target form and each term.

- `Protected`, `Listable`.
- `Coefficient[expr, form, 0]` picks out terms that do NOT contain `form`.
- `n` may be negative: `Coefficient[a/x + b x, x, -1]` is `a`, and a term in
  `1/x` is not part of the `x^0` coefficient (`Coefficient[x1/e + x2, e, 0]`
  is `x2`).
- A term whose other factors put `form` in a denominator (`x/(1 + x)` for form
  `x`) has no coefficient of any order; factors that merely contain `form`
  elsewhere count (`Coefficient[x Sin[x] + x, x]` is `1 + Sin[x]`).
- `Coefficient[expr, form, n]` stays unevaluated when `n` is not an explicit
  integer (a symbol, `Real`, or `Rational`).
- A number is not a variable. `Coefficient[expr, 1]`, `Coefficient[3 + 2 x, 2]`,
  `Coefficient[e, 1/2]` and `Coefficient[e, I]` are `Coefficient::ivar` and
  stay unevaluated, as in the reference. The constant term is
  `Coefficient[expr, x, 0]`. These had answered `0`, or `x` for
  `Coefficient[3 + 2 x, 2]`, or `1` for `(1 + x)^2`. A symbolic constant is a
  valid form: `Coefficient[a + 3 Pi + Pi x, Pi]` is `3 + x`.
- A number factor of a term is its coefficient and never merges with a radical
  of the same base. `Coefficient[a + 2 Sqrt[2], Sqrt[2]]` is `2`; it was `0`,
  because `2 Sqrt[2]` was read as `2^(3/2)`.
- Expands only in `form`, as the reference does, after taking out the factors
  free of it: `Coefficient[(a l^2 + b l^2 + c)/d, l, 2]` is `(a + b)/d` and
  `Coefficient[(a + b) x/c + d x, x]` is `(a + b)/c + d` (v0.592).
- Treats distinct transcendental powers as algebraically unrelated (e.g., `x^s` is treated as a separate base from `x`).

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [Real](../../expression-information/Real/), [Rational](../../arithmetic/Rational/)

- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), Ch. 3 (monomial extraction from polynomial normal forms).
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)

## Notes & additional examples

### Notes

`Coefficient[expr, form]` returns the coefficient of `form^1` after expanding
`expr`, while the three-argument `Coefficient[expr, form, n]` extracts the
coefficient of `form^n`. Using `n = 0` recovers the term free of `form`, e.g.
the constant `c` in `a x^2 + b x + c`. The extracted coefficient retains any
other variables, so the `x^2` coefficient of `3 x^2 y + 2 x y` is `3 y`. The
`form` is matched structurally against the bases of products, and `n` may be a
non-negative integer (or a rational for Laurent/Puiseux expressions). It scales
to high degrees — extracting the central binomial coefficient
`C(50, 25) = 126410606437752` from `(1 + x)^50` directly — and `form` need not be
a single variable: passing the monomial `a^2 b^2` picks out its coefficient `6`
in `(a + b)^4`.
