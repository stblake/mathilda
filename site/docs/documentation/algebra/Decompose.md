# Decompose

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Decompose[poly, x]`**

decomposes the univariate polynomial poly into the deepest possible composition {p1, p2, ..., pk} such that poly == p1\[p2\[...\[pk\[x\]\]...\]\], with each pi a polynomial of degree \>= 2 in x. Returns {poly} if no nontrivial decomposition exists.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= Decompose[x^4 + 6 x^2 + 10, x]
Out[1]= {10 + 6 x + x^2, x^2}

In[2]:= Decompose[x^6 + 6 x^4 + 12 x^2 + 8, x]
Out[2]= {8 + 12 x + 6 x^2 + x^3, x^2}

In[3]:= Decompose[x^4 + 2 x^3 + 3 x^2 + 2 x + 5, x]
Out[3]= {5 + 2 x + x^2, x + x^2}

In[4]:= Decompose[x^6, x]
Out[4]= {x^2, x^3}
```

Three layers: the list reads from the outermost polynomial to the innermost

```mathematica
In[5]:= Decompose[(x^2 + x)^4 + 3 (x^2 + x)^2 + 1, x]
Out[5]= {1 + 3 x + x^2, x^2, x + x^2}
```

Composing the layers again gives back the expanded polynomial

```mathematica
In[6]:= Fold[#2 /. x -> #1 &, x, Reverse[{1 + 3 x + x^2, x^2, x + x^2}]] // Expand
Out[6]= 1 + 3 x^2 + 6 x^3 + 4 x^4 + 4 x^5 + 6 x^6 + 4 x^7 + x^8
```

A polynomial in x^8 splits all the way down

```mathematica
In[7]:= Decompose[x^8 - 1, x]
Out[7]= {-1 + x^2, x^2, x^2}
```

No nontrivial decomposition: the polynomial itself, in a list

```mathematica
In[8]:= Decompose[x^4 + x + 1, x]
Out[8]= {1 + x + x^4}
```

Symbolic coefficients are allowed

```mathematica
In[9]:= Decompose[x^4 - 2 x^2 + a, x]
Out[9]= {a - 2 x + x^2, x^2}
```

T6 is a cubic in x^2, because T6 is T3 composed with T2

```mathematica
In[10]:= Decompose[ChebyshevT[6, x], x]
Out[10]= {-1 + 18 x - 48 x^2 + 32 x^3, x^2}
```

## Implementation notes

**Algorithm.** `builtin_decompose` (`src/poly/poly.c`) finds polynomials with f(x) = g(h(x)), deg(h) ≥ 2. It first verifies the input is a polynomial in x via `internal_polynomialq` (returns `NULL`/unevaluated otherwise) and then calls the recursive driver `decompose_recursive`. That driver expands f, takes its degree n, and applies two reductions in order: (1) a common-degree shortcut — if the gcd `d` of the degrees of all nonzero monomials exceeds 1, every term is divisible by x^d, so it substitutes y = x^d and recurses; (2) trial composition (the Kozen–Landau scheme) — for each proper divisor s of n it builds the candidate inner polynomial of degree s by matching the high-order coefficients of `a_n*(x^s)^r` against f (solving for each coefficient with `exact_poly_div` over the non-x variables), then divides f by successive powers of the candidate inner h with `poly_div_rem`, accepting the decomposition only if every remainder is x-free and the final quotient is zero. The outer factor list `Lg` from the recursion is concatenated with the inner h to form the returned `List`. If no decomposition is found it returns `{f}`.

**Data structures.** `Expr*` polynomial trees throughout; coefficients are extracted with `get_coeff`/`get_all_coeffs_expanded` and variables collected via `collect_variables`. Exact divisions use the multivariate `exact_poly_div` and `poly_div_rem` helpers in the same file.

**Complexity / limits.** Univariate decomposition over the polynomial's coefficient domain; multivariate coefficients are tolerated through the variable-list machinery. Cost is dominated by repeated `expr_expand` and `poly_div_rem` over the divisors of n.

**Attributes:** `Listable`, `Protected`.

## References

- D. Kozen and S. Landau, "Polynomial Decomposition Algorithms", J. Symbolic Computation 7 (1989).
- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebra.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_poly.c`](https://github.com/stblake/mathilda/blob/main/tests/test_poly.c)

## Notes & additional examples

### Notes

`Decompose[poly, x]` returns `{p1, p2, ..., pk}` with `poly == p1[p2[...[pk[x]]...]]` and each `pi` of degree at least 2. In `Decompose[x^4 + 6 x^2 + 10, x]` the outer layer is `10 + 6 x + x^2` and the inner layer is `x^2`. The inner layer need not be a power: `x^4 + 2 x^3 + 3 x^2 + 2 x + 5` is a quadratic in `x + x^2`. When the exponents of `x` have a common divisor `d`, the inner layer is taken as `x^d` first, so `x^6` gives `{x^2, x^3}`.

- A polynomial with no nontrivial decomposition, or of degree below 2, is returned as `{poly}`. Every polynomial of prime degree is of this kind.
- The layers are not unique: linear changes of variable can be moved between neighbouring layers.
- A decomposition reduces solving `poly == 0` to solving a chain of lower degree equations.
