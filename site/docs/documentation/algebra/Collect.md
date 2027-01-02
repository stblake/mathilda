# Collect

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Collect[expr, x]`**

expands expr and gathers terms with the same power of x, returning a sum of the form Sum\[c\_k x^k\] with each c\_k free of x.

**`Collect[expr, {x1, x2, ...}]`**

collects with respect to each xi in turn (nested grouping).

**`Collect[expr, x, f]`**

applies f to each coefficient before re-assembling the sum, useful for f = Simplify or f = Factor.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= Collect[a x + b y + c x + d y, x]
Out[1]= (a + c) x + b y + d y

In[2]:= Collect[a x^4 + b x^4 + 2 a^2 x - 3 b x + x - 7, x]
Out[2]= -7 + (1 + 2 a^2 - 3 b) x + (a + b) x^4

In[3]:= Collect[a Sqrt[x] + Sqrt[x] + x^(2/3) - c x + 3x - 2b x^(2/3) + 5, x]
Out[3]= 5 + (1 + a) Sqrt[x] + (1 - 2 b) x^(2/3) + (3 - c) x

In[4]:= Collect[1 + 3 Sqrt[1 + x^2] + x Sqrt[1 + x^2], Power[_, 1/2]]
Out[4]= 1 + (3 + x) Sqrt[1 + x^2]

In[5]:= Collect[a f[1] + b f[1] + c f[2] + d f[2], f[_]]
Out[5]= (a + b) f[1] + (c + d) f[2]
```

### Applications (4)

```mathematica
In[6]:= Collect[a x^2 + b x^2 + c x + x, x]
Out[6]= (1 + c) x + (a + b) x^2

In[7]:= Collect[(1 + x + y)^3, x]
Out[7]= 1 + x^3 + 3 y + 3 y^2 + y^3 + x^2 (3 + 3 y) + x (3 + 6 y + 3 y^2)

In[8]:= Collect[Expand[(1 + x)^4 (1 + y)^2], x, Factor]
Out[8]= (1 + y)^2 + 4 x (1 + y)^2 + 6 x^2 (1 + y)^2 + 4 x^3 (1 + y)^2 + x^4 (1 + y)^2

In[9]:= Collect[(x + y + z)^2, {x, y}]
Out[9]= x^2 + y^2 + 2 y z + z^2 + x (2 y + 2 z)
```

## Implementation notes

**Algorithm.** `builtin_collect` (in `src/poly/poly.c`) groups an expression by powers of one or more keys, delegating to the recursive worker `collect_internal`. For each key it expands the expression with respect to that key (`expr_expand_patt`), except when the key is itself a `Plus` — there expansion would distribute the subterm and is skipped so e.g. `Collect[a(c+s)+b(c+s), c+s]` stays grouped. Each summand is decomposed into base–power form; terms are bucketed by the exponent at which the key appears (single-base keys group by the rational/symbolic exponent ratio, multi-factor monomial keys by the integer multiplicity from `get_k`). The collected coefficients are summed and, if a third head argument `h` is given, wrapped with `h`. It threads over `List`, equations and inequalities (skipping operator slots in `Inequality`), and recurses across multiple keys.

**Data structures.** Base–power lists (as in `Coefficient`) for term decomposition; results are rebuilt with `internal_times`/`Plus` and re-evaluated through `eval_and_free`.

- `Protected`.
- Automatically threads over lists, equations, inequalities, and logic functions.
- Effectively writes `expr` as a polynomial in `x` or a fractional power of `x`.
- `Collect[expr, var, h]` applies `h` to the expression that forms the coefficient of each term obtained. `h` runs at the caller's level (v0.6176), so `Collect[e, v, Together]` gives `Together`'s user-level factored form, as in the reference (`(a b)/(x0 (1 + x0))`, not `(a b)/(x0 + x0^2)`).
- `var` may be a pattern (`Power[_, 1/2]`, `f[_]`, `x^_`, `p | q`, `f[n_] /; n > 0`). Every distinct subexpression of `expr` that matches it, at levels 1 to Infinity, becomes a collection variable of its own, in canonical order (v0.516).
- Numeric coefficients are never powers of the key: `Collect[2 x + 2 y, Sqrt[2]]` stays `2 x + 2 y` (v0.516).
- A fractional power of another power of the key's base is not a power of the key: `Collect[E^x + Sqrt[E^(2 x)], E^x]` stays `E^x + Sqrt[E^(2 x)]`, because `Sqrt[E^(2 x)]` is `E^x` only where `-Pi/2 < Im[x] <= Pi/2` (v0.6962; it was `2 E^x`). An integer power still counts: `(E^(2 x))^3` is `(E^x)^6`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Together](../../algebra/Together/)

- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_collect_corpus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_collect_corpus.c)
- Tests: [`tests/test_feyncalc_round14.c`](https://github.com/stblake/mathilda/blob/main/tests/test_feyncalc_round14.c)
- Tests: [`tests/test_lean_certify.c`](https://github.com/stblake/mathilda/blob/main/tests/test_lean_certify.c)

## Notes & additional examples

### Notes

`Collect[expr, x]` expands `expr` and gathers terms by power of `x`, leaving each coefficient free of `x`. A third argument applies a function (e.g. `Factor` or `Simplify`) to each coefficient before reassembly; a list of variables groups by each in turn.
