# CountRoots

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CountRoots[poly, x]`**

The number of real roots of the univariate polynomial poly, counted with multiplicity.

**`CountRoots[poly, {x, a, b}]`**

The number of roots in the closed interval \[a, b\] (a, b real or +-Infinity), or in the closed rectangle with opposite corners a and b when they are complex. Exact: Sturm sequences on the squarefree factors; exact boundary counts and certified isolation for a rectangle. Rational (or approximate) coefficients.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= CountRoots[Product[x - k, {k, 1, 20}] - x^19/2^23, x]
Out[1]= 10
```

Two roots 1.4*10^-21 apart

```mathematica
In[2]:= CountRoots[x^40 - 2 (10 x - 1)^2, {x, 0, 1/5}]
Out[2]= 2
```

```mathematica
In[3]:= CountRoots[(x - 1)^2 (x - 3), {x, 1, 3}]
Out[3]= 3
```

1, I on corners; 2 inside

```mathematica
In[4]:= CountRoots[x^12 - 1, {x, 0, 1 + I}]
Out[4]= 4
```

### Applications (8)

Real roots

```mathematica
In[5]:= CountRoots[x^5 - 3 x + 1, x]
Out[5]= 3
```

Real roots in a closed interval

```mathematica
In[6]:= CountRoots[x^5 - 3 x + 1, {x, 0, 2}]
Out[6]= 2
```

Roots are counted with multiplicity

```mathematica
In[7]:= CountRoots[(x - 1)^3 (x + 2), x]
Out[7]= 4
```

Complex ends give a rectangle

```mathematica
In[8]:= CountRoots[x^4 + 1, {x, -1 - I, 1 + I}]
Out[8]= 4
```

1 and I on the corners, two roots inside

```mathematica
In[9]:= CountRoots[x^12 - 1, {x, 0, 1 + I}]
Out[9]= 4
```

Two roots 1.4*10^-21 apart, separated exactly

```mathematica
In[10]:= CountRoots[x^40 - 2 (10 x - 1)^2, {x, 0, 1/5}]
Out[10]= 2
```

All 50 roots in [-1, 1]

```mathematica
In[11]:= CountRoots[ChebyshevT[50, x], {x, -1, 1}]
Out[11]= 50
```

An irrational coefficient: CountRoots::nmet, unevaluated

```mathematica
In[12]:= CountRoots[x^2 - Sqrt[2], x]
Out[12]= CountRoots[-Sqrt[2] + x^2, x]
```

## Algorithm

Mathilda -- CountRoots[poly, x] and CountRoots[poly, {x, a, b}]: the number of roots of a univariate polynomial, counted with multiplicity.

```text
  CountRoots[p, x]            real roots
  CountRoots[p, {x, a, b}]    real a, b (or +-Infinity): roots in [a, b];
                              complex a, b: roots in the closed rectangle
                              with opposite corners a and b
```

The answer is exact. The coefficients must be rational numbers (an approximate coefficient stands for its exact binary value); a Gaussian rational coefficient is allowed for a real count. Anything else -- a second variable (CountRoots::nuniv), an irrational or non-polynomial term (CountRoots::nmet) -- stays unevaluated.

METHOD. p is split into its squarefree decomposition p = c prod f_i^e_i (FLINT), so the f_i are squarefree and pairwise coprime; each contributes e_i times its number of distinct roots.

```text
  real interval   Sturm's theorem on f_i: the number of distinct roots in
                  (a, b] is V(a) - V(b), V the sign changes of the Sturm
                  sequence f, f', -rem(f, f'), ... (computed as primitive
                  pseudo-remainders with the sign of lc^delta restored);
                  one more when f(a) = 0. Endpoints are exact rationals or
                  infinite (the sign of the leading terms).
  complex box     the roots on the boundary are counted EXACTLY: on the edge
                  Im z = c (c rational), f(t + I c) = U(t) + I V(t) with U,
                  V in Q[t], and the roots there are the real roots of
                  gcd(U, V), counted on the edge by Sturm (likewise for the
                  vertical edges; a root at a corner is on two edges and is
                  counted once). The interior count comes from certified
                  isolating balls of every complex root (arb_fmpz_poly_
                  complex_roots): a ball strictly inside is inside; a ball
                  meeting the boundary is either a boundary root or not
                  yet resolved, and the precision is raised until the
                  number of boundary-meeting balls equals the exact number
                  of boundary roots.
```

Attributes: Protected. Surfaces: symbolic (a polynomial in, an Integer out), so no NDArray / packed / Compile[] kernel; the audits' EXEMPT lists record this.

Memory contract: takes ownership of res but never frees it; returns NULL (unevaluated) or an owned result.

## Implementation notes

**Algorithm.** `builtin_countroots` (`src/poly/countroots.c`, built with FLINT and MPFR):

1. Read the range with `cr_endpoint`: exact rationals, any approximate end by its exact binary value, or `+-Infinity`.
2. Extract the coefficients (`cr_coefficients`) and split each into Gaussian-rational parts (`cr_to_gauss`). Two polynomials `P` and `Q` hold the real and imaginary parts. A real count with Gaussian coefficients uses `gcd(P, Q)`.
3. Answer the degenerate cases directly: the zero polynomial gives `Infinity`, and a constant gives `0`.
4. Split `P` into its squarefree factors (`fmpz_poly_factor_squarefree`). Each factor `f_i` of multiplicity `e_i` contributes `e_i` times its number of distinct roots.
5. **Real interval.** `cr_count_real` uses Sturm's theorem. The sequence comes from `cr_sturm_init`: primitive pseudo-remainders with the sign of `lc^delta` restored. `cr_sturm_V` counts sign changes at an exact end or by leading-term signs at an infinite one, and the count is `V(a) - V(b)`, plus one when `f(a) = 0`.
6. **Complex rectangle.** `cr_count_box` counts the boundary roots exactly. On each edge `cr_restrict_line` writes `f(t + I c) = U(t) + I V(t)`, and Sturm counts the real roots of `gcd(U, V)`, with a corner counted once. The interior comes from certified isolating balls (`arb_fmpz_poly_complex_roots`). Precision is raised until the number of balls meeting the boundary equals the exact number of boundary roots.

**Data structures.** FLINT `fmpq_poly_t` and `fmpz_poly_t`, an `fmpz_poly_factor_t` for the squarefree split, a `CrSturm` array of sequence polynomials, and arb/acb balls for the rectangle.

**Complexity / limits.** The real count is exact and polynomial in degree and coefficient size, with no numerics involved. It separates roots `1.4*10^-21` apart. The rectangle count is exact too, but its cost grows with how close an interior root lies to the boundary. A second variable gives `CountRoots::nuniv`. An irrational coefficient such as `Sqrt[2]`, or a complex-coefficient rectangle, gives `CountRoots::nmet`. In both cases the call stays unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [Infinity](../../mathematical-constants/Infinity/), [Protected](../../expression-information/Protected/), [Compile](../../control-flow/Compile/)

- J. C. F. Sturm, "Mémoire sur la résolution des équations numériques" (1829), Sturm sequences.
- F. Johansson, "Arb: efficient arbitrary-precision midpoint-radius interval arithmetic", IEEE Trans. Computers 66 (2017).
- Source: [`src/poly/countroots.c`](https://github.com/stblake/mathilda/blob/main/src/poly/countroots.c)
- Specification: [`docs/spec/builtins/solutions-of-equations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/solutions-of-equations.md)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_countroots.c`](https://github.com/stblake/mathilda/blob/main/tests/test_countroots.c)

## Notes & additional examples

### Notes

- `CountRoots[poly, x]` counts real roots with multiplicity. `CountRoots[poly, {x, a, b}]` counts roots in the closed interval `[a, b]` (either end may be infinite), or in the closed rectangle with opposite corners `a` and `b` when either is complex.
- The count is exact. A squarefree decomposition and Sturm sequences handle the real case. In the rectangle case, boundary roots are counted exactly and certified isolating balls count the interior.
- Coefficients must be rational. An approximate coefficient stands for its exact binary value, and Gaussian rationals are allowed for a real count. An irrational coefficient gives `CountRoots::nmet`, and a second variable gives `CountRoots::nuniv`. In both cases the call stays unevaluated.
- The zero polynomial gives `Infinity`.
- Attributes: `Protected`.
