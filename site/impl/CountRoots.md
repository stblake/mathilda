---
source: src/poly/countroots.c
references:
  - "J. C. F. Sturm, \"Mémoire sur la résolution des équations numériques\" (1829), Sturm sequences."
  - "F. Johansson, \"Arb: efficient arbitrary-precision midpoint-radius interval arithmetic\", IEEE Trans. Computers 66 (2017)."
---
**Algorithm.** `builtin_countroots` (`src/poly/countroots.c`, built with FLINT and MPFR):

1. Read the range with `cr_endpoint`: exact rationals, any approximate end by its exact binary value, or `+-Infinity`.
2. Extract the coefficients (`cr_coefficients`) and split each into Gaussian-rational parts (`cr_to_gauss`). Two polynomials `P` and `Q` hold the real and imaginary parts. A real count with Gaussian coefficients uses `gcd(P, Q)`.
3. Answer the degenerate cases directly: the zero polynomial gives `Infinity`, and a constant gives `0`.
4. Split `P` into its squarefree factors (`fmpz_poly_factor_squarefree`). Each factor `f_i` of multiplicity `e_i` contributes `e_i` times its number of distinct roots.
5. **Real interval.** `cr_count_real` uses Sturm's theorem. The sequence comes from `cr_sturm_init`: primitive pseudo-remainders with the sign of `lc^delta` restored. `cr_sturm_V` counts sign changes at an exact end or by leading-term signs at an infinite one, and the count is `V(a) - V(b)`, plus one when `f(a) = 0`.
6. **Complex rectangle.** `cr_count_box` counts the boundary roots exactly. On each edge `cr_restrict_line` writes `f(t + I c) = U(t) + I V(t)`, and Sturm counts the real roots of `gcd(U, V)`, with a corner counted once. The interior comes from certified isolating balls (`arb_fmpz_poly_complex_roots`). Precision is raised until the number of balls meeting the boundary equals the exact number of boundary roots.

**Data structures.** FLINT `fmpq_poly_t` and `fmpz_poly_t`, an `fmpz_poly_factor_t` for the squarefree split, a `CrSturm` array of sequence polynomials, and arb/acb balls for the rectangle.

**Complexity / limits.** The real count is exact and polynomial in degree and coefficient size, with no numerics involved. It separates roots `1.4*10^-21` apart. The rectangle count is exact too, but its cost grows with how close an interior root lies to the boundary. A second variable gives `CountRoots::nuniv`. An irrational coefficient such as `Sqrt[2]`, or a complex-coefficient rectangle, gives `CountRoots::nmet`. In both cases the call stays unevaluated.
