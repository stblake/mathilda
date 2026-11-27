# FLINT context

19 routine(s) in the ``FLINT` `` context — direct access to the FLINT-backed kernels.

## Building with FLINT

These routines require Mathilda to be compiled against [FLINT](https://flintlib.org/) **>= 3.0** (the release that merged ANTIC for number-field arithmetic). FLINT is **optional** and **auto-detected**: the makefile enables it (`USE_FLINT=1`, the default) whenever `pkg-config` reports `flint >= 3.0`, and otherwise prints a warning and falls back to `USE_FLINT=0` — the classical, still-rigorous algebraic-extension and numeric paths.

```bash
# Install FLINT >= 3.0
brew install flint                    # macOS (Homebrew)
sudo apt install libflint-dev         # Ubuntu 24.04+/Debian Bookworm+

# Build — FLINT is picked up automatically
make -j

# Force it off (classical fallback):
make -j USE_FLINT=0
```

Confirm the installed version with `pkg-config --modversion flint`. When FLINT is unavailable these `` `FLINT` `` routines are not registered, and the public builtins that delegate to them (`Factor`, `PolynomialGCD`, `Cancel`, `Together`, `Zeta`, …) transparently use the classical implementations.

- [`FLINT`PolynomialGCD`](PolynomialGCD.md) — FLINT`PolynomialGCD[a, b] gives the monic greatest common divisor of the polynomials a and b over the rationals, computed directly via FLINT (fmpq_mpoly_gcd). Multivariate. Returns unevaluated if an argument is not a polynomial over Q.  _(Stable)_
- [`FLINT`Resultant`](Resultant.md) — FLINT`Resultant[a, b, x] gives the resultant of the polynomials a and b eliminating the variable x, over the rationals, computed directly via FLINT (fmpq_mpoly_resultant). Other variables are treated as coefficients. Returns unevaluated if out of scope.  _(Stable)_
- [`FLINT`Factor`](Factor.md) — FLINT`Factor[p] gives the irreducible factorisation of the polynomial p over the rationals, computed directly via FLINT (fmpq_mpoly_factor), as Times[const, factor^exp, ...]. Multivariate. Returns unevaluated if p is not a polynomial over Q.  _(Stable)_
- [`FLINT`FactorSquareFree`](FactorSquareFree.md) — FLINT`FactorSquareFree[p] gives the squarefree factorisation of the polynomial p over the rationals, computed directly via FLINT (fmpq_mpoly_factor_squarefree). Returns unevaluated if out of scope.  _(Stable)_
- [`FLINT`Det`](Det.md) — FLINT`Det[m] gives the determinant of the square matrix m when every entry is an integer or rational, computed exactly and directly via FLINT (fmpq_mat_det). Returns unevaluated for a matrix with any non-rational entry.  _(Stable)_
- [`FLINT`Inverse`](Inverse.md) — FLINT`Inverse[m] gives the inverse of the square matrix m when every entry is an integer or rational, computed exactly via FLINT (fmpq_mat_inv). Returns unevaluated for a singular or non-rational matrix.  _(Stable)_
- [`FLINT`LinearSolve`](LinearSolve.md) — FLINT`LinearSolve[m, b] solves the square system m.x == b exactly via FLINT (fmpq_mat_solve) when m is a nonsingular rational matrix and b a rational vector or matrix. Returns unevaluated for a non-square, singular, or non-rational system.  _(Stable)_
- [`FLINT`RowReduce`](RowReduce.md) — FLINT`RowReduce[m] gives the reduced row echelon form of the matrix m when every entry is an integer or rational, computed exactly via FLINT (fmpq_mat_rref). Returns unevaluated for a matrix with any non-rational entry.  _(Stable)_
- [`FLINT`MatrixRank`](MatrixRank.md) — FLINT`MatrixRank[m] gives the rank of the matrix m when every entry is an integer or rational, computed exactly via FLINT (fmpq_mat_rref). Returns unevaluated for a matrix with any non-rational entry.  _(Stable)_
- [`FLINT`PolynomialHermiteForm`](PolynomialHermiteForm.md) — FLINT`PolynomialHermiteForm[m, x, opts] gives the Hermite normal form of the module over K[x] spanned by the rows of the polynomial matrix m: upper triangular, monic pivots, entries above each pivot of lower degree, zero rows dropped (the module must have full column rank). K is Q, GF(p) with Modulus -> p, or Q[t]/(mu) with Extension -> {t, mu}; "DeterminantMultiple" -> D (a multiple of the determinant of the module) reduces entries modulo D during the elimination; "Products" -> {gens, table} takes the module spanned by the products of the rows with gens in the algebra with basis w_0..w_(m-1) and w_i w_j = f w_k (table[[i+1, j+1]] = {k, f}); "Denominator" -> den gives {H, den'} for the module m/den in lowest terms (factors of den, over the prime field, dividing every entry removed). Computed via FLINT gr_poly. Returns unevaluated if out of scope.  _(Stable)_
- [`FLINT`PolynomialDetAdjugate`](PolynomialDetAdjugate.md) — FLINT`PolynomialDetAdjugate[m, x, opts] gives {det, adj} for the square polynomial matrix m over K[x]: its determinant and its adjugate, with adj . m == det IdentityMatrix. K and the field opts as for FLINT`PolynomialHermiteForm, and "Products" -> {gens, table} as there (m replaced by the products of its rows with gens). Computed via FLINT gr_mat. Returns unevaluated if out of scope.  _(Stable)_
- [`FLINT`PolynomialWeakPopovForm`](PolynomialWeakPopovForm.md) — FLINT`PolynomialWeakPopovForm[m, x, shifts, opts] reduces the rows of the polynomial matrix m over K[x] (same module) until their leading columns are distinct: the leading column of a row maximises k deg(e_j) + shifts[[j]], k given by "DegreeScale" -> k (default 1), and two rows with the same leading column are reduced by cancelling the leading term of the one of greater key against x^s times the other. K and the field opts as for FLINT`PolynomialHermiteForm. Computed via FLINT gr_poly. Returns unevaluated if out of scope.  _(Stable)_
- [`FLINT`PolynomialQuotientRemainder`](PolynomialQuotientRemainder.md) — FLINT`PolynomialQuotientRemainder[a, b, x, opts] gives {q, r} with a == q b + r and deg r < deg b, over K[x]: K is Q, GF(p) with Modulus -> p, or Q[t]/(mu) with Extension -> {t, mu} (coefficients polynomials in t, reduced modulo mu). Computed via FLINT gr_poly. Returns unevaluated if out of scope.  _(Stable)_
- [`FLINT`PolynomialExtendedGCD`](PolynomialExtendedGCD.md) — FLINT`PolynomialExtendedGCD[a, b, x, opts] gives {g, {s, t}} with g the monic greatest common divisor of a and b over K[x] and s a + t b == g. K and opts as for FLINT`PolynomialQuotientRemainder. Computed via FLINT gr_poly. Returns unevaluated if out of scope.  _(Stable)_
- [`FLINT`PolynomialFieldGCD`](PolynomialFieldGCD.md) — FLINT`PolynomialFieldGCD[a, b, x, opts] gives the monic greatest common divisor of a and b over K[x]. K and opts as for FLINT`PolynomialQuotientRemainder; over Q[t]/(mu) the certified modular algorithm is used (no coefficient growth with the field degree). Computed via FLINT. Returns unevaluated if out of scope.  _(Stable)_
- [`FLINT`Zeta`](Zeta.md) — FLINT`Zeta[s] gives the numeric value of the Riemann zeta function at the numeric argument s (real or complex), computed to the precision of s (machine precision for exact s) via FLINT's rigorous acb arithmetic (acb_dirichlet_zeta). Unevaluated for symbolic s or at the pole s = 1.  _(Stable)_
- [`FLINT`HurwitzZeta`](HurwitzZeta.md) — FLINT`HurwitzZeta[s, a] gives the numeric value of the Hurwitz zeta function via FLINT (acb_dirichlet_hurwitz), to the precision of the arguments. Unevaluated for symbolic arguments or at a pole.  _(Stable)_
- [`FLINT`PolyGamma`](PolyGamma.md) — FLINT`PolyGamma[n, z] gives the numeric value of the n-th derivative of the digamma function (n = 0 is digamma) via FLINT (acb_polygamma), to the precision of the arguments. Unevaluated for symbolic arguments or at a pole.  _(Stable)_
- [`FLINT`StieltjesGamma`](StieltjesGamma.md) — FLINT`StieltjesGamma[n] and FLINT`StieltjesGamma[n, a] give the numeric value of the n-th Stieltjes constant (generalized, at a) for a non-negative integer n, via FLINT (acb_dirichlet_stieltjes). Unevaluated for negative or non-integer n.  _(Stable)_
