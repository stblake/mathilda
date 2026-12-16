# FLINT context

Mathilda transparently accelerates a number of core algebraic and numeric
operations with [FLINT](https://flintlib.org/) (Fast Library for Number Theory)
and its Arb/`acb` ball-arithmetic layer. Those kernels normally run *behind* the
ordinary `System`` builtins — `Factor`, `Cancel`, `Det`, `Zeta`, and friends —
choosing the FLINT path automatically when the input is in scope and falling
back to the native implementation otherwise.

The ``FLINT` `` context exposes those same kernels **directly**, with no
dispatch heuristics, coercion, or symbolic post-processing in the way. Each
routine either returns the exact/rigorous FLINT result or leaves the call
unevaluated when its argument is out of FLINT's scope (a non-polynomial, a
matrix with a symbolic entry, a symbolic numeric argument, a pole, …). They are
useful for benchmarking the accelerated path, for forcing the exact kernel, and
for understanding exactly what FLINT contributes to the system.

All ``FLINT` `` routines carry the `Protected` attribute. They are only present
when Mathilda is built with FLINT support (`USE_FLINT`; the numeric routines
additionally require `USE_MPFR`); otherwise the symbols are absent and the calls
stay unevaluated.

Polynomial algebra works over the rationals **Q** (`fmpq_mpoly`), the linear
algebra over rational matrices (`fmpq_mat`), and the numerics over the complex
plane with rigorous `acb` ball arithmetic (`acb_dirichlet`).

---

## Polynomial algebra

Exact, multivariate polynomial operations over Q, computed directly by FLINT's
`fmpq_mpoly` layer.

## FLINT`PolynomialGCD

`` FLINT`PolynomialGCD[a, b] `` gives the monic greatest common divisor of the
polynomials `a` and `b` over the rationals, computed directly via FLINT
(`fmpq_mpoly_gcd`). It is multivariate and returns unevaluated if either
argument is not a polynomial over Q.

```mathematica
In[1]:= FLINT`PolynomialGCD[x^2 - 1, x^2 - x]
Out[1]= -1 + x

In[2]:= FLINT`PolynomialGCD[x^2 - y^2, x^2 + 2 x y + y^2]
Out[2]= x + y
```

## FLINT`Resultant

`` FLINT`Resultant[a, b, x] `` gives the resultant of the polynomials `a` and
`b` eliminating the variable `x`, over the rationals, computed directly via
FLINT (`fmpq_mpoly_resultant`). Other variables are treated as coefficients.
Returns unevaluated if out of scope.

```mathematica
In[1]:= FLINT`Resultant[x^2 - 1, x - 2, x]
Out[1]= 3
```

## FLINT`Factor

`` FLINT`Factor[p] `` gives the irreducible factorisation of the polynomial `p`
over the rationals, computed directly via FLINT (`fmpq_mpoly_factor`), as
`Times[const, factor^exp, …]`. It is multivariate and returns unevaluated if `p`
is not a polynomial over Q.

```mathematica
In[1]:= FLINT`Factor[x^4 - 1]
Out[1]= (-1 + x) (1 + x) (1 + x^2)
```

## FLINT`FactorSquareFree

`` FLINT`FactorSquareFree[p] `` gives the squarefree factorisation of the
polynomial `p` over the rationals, computed directly via FLINT
(`fmpq_mpoly_factor_squarefree`). Returns unevaluated if out of scope.

```mathematica
In[1]:= FLINT`FactorSquareFree[(x - 1)^2 (x + 1)]
Out[1]= (1 + x) (-1 + x)^2
```

---

## Exact linear algebra

Exact rational-matrix operations, computed directly by FLINT's `fmpq_mat`
layer. Every entry must be an integer or a rational; a matrix with any
non-rational entry leaves the call unevaluated.

## FLINT`Det

`` FLINT`Det[m] `` gives the determinant of the square matrix `m` when every
entry is an integer or rational, computed exactly and directly via FLINT
(`fmpq_mat_det`). Returns unevaluated for a matrix with any non-rational entry.

```mathematica
In[1]:= FLINT`Det[{{1, 2}, {3, 4}}]
Out[1]= -2
```

## FLINT`Inverse

`` FLINT`Inverse[m] `` gives the inverse of the square matrix `m` when every
entry is an integer or rational, computed exactly via FLINT (`fmpq_mat_inv`).
Returns unevaluated for a singular or non-rational matrix.

```mathematica
In[1]:= FLINT`Inverse[{{1, 2}, {3, 4}}]
Out[1]= {{-2, 1}, {3/2, -1/2}}
```

## FLINT`LinearSolve

`` FLINT`LinearSolve[m, b] `` solves the square system `m.x == b` exactly via
FLINT (`fmpq_mat_solve`) when `m` is a nonsingular rational matrix and `b` a
rational vector or matrix. Returns unevaluated for a non-square, singular, or
non-rational system.

```mathematica
In[1]:= FLINT`LinearSolve[{{1, 2}, {3, 4}}, {5, 6}]
Out[1]= {-4, 9/2}
```

## FLINT`RowReduce

`` FLINT`RowReduce[m] `` gives the reduced row echelon form of the matrix `m`
when every entry is an integer or rational, computed exactly via FLINT
(`fmpq_mat_rref`). Returns unevaluated for a matrix with any non-rational entry.

```mathematica
In[1]:= FLINT`RowReduce[{{1, 2, 3}, {4, 5, 6}}]
Out[1]= {{1, 0, -1}, {0, 1, 2}}
```

## FLINT`MatrixRank

`` FLINT`MatrixRank[m] `` gives the rank of the matrix `m` when every entry is
an integer or rational, computed exactly via FLINT (`fmpq_mat_rref`). Returns
unevaluated for a matrix with any non-rational entry.

```mathematica
In[1]:= FLINT`MatrixRank[{{1, 2}, {2, 4}}]
Out[1]= 1
```

---

## Polynomial matrices over K[x]

Exact operations on matrices of univariate polynomials over a field K, on FLINT's
generic rings (`gr_poly`, `gr_mat`) with one implementation for each choice of K:

| K | option | coefficients |
|---|---|---|
| Q | none | rationals |
| GF(p), p a word-size prime | `Modulus -> p` | integers in `[0, p)` (a rational input `a/b` is `a b^-1 mod p`) |
| Q(θ) = Q[t]/(μ), μ irreducible over Q | `Extension -> {t, μ}` | polynomials in `t` of degree < deg μ, reduced on input |
| GF(p^f) = GF(p)[t]/(μ), μ irreducible modulo p | `Modulus -> p` with `Extension -> {t, μ}` | polynomials in `t` of degree < f with coefficients in `[0, p)` (v0.7050) |
| Q(p₁, …, p_r) | `"Parameters" -> {p1, ...}` | rational functions in the parameters (v0.6569) |
| Q(θ)(p₁, …, p_r) | `"Parameters" -> {...}` with `Extension -> {t, μ}` | polynomials in `t` (degree < deg μ) whose coefficients are rational functions in the parameters (v0.6569) |

**The finite field GF(p^f).** It is FLINT's `fq_nmod`, through the generic ring
layer: `_gr_ctx_init_fq_nmod_from_ref` over a context with the given modulus μ mod p.
- A rational coefficient `a/b` of μ or of an entry becomes `a b^-1 mod p`. A
  denominator divisible by p, or a μ that is reducible modulo p, leaves the call
  unevaluated.
- Every kernel below runs over it: Hermite forms (with `"Products"`,
  `"DeterminantMultiple"` and `"Denominator"`), weak Popov forms, determinants and
  adjugates, division, extended gcd and gcd, structure constants and reduced
  coordinates.
- The `"Denominator"` of a Hermite form must lie over GF(p). Its common factor with
  the entries is the gcd over GF(p) of it and every t-coefficient of every entry, as
  in the package's `idealReduce` for `fieldGFq`: a gcd over GF(p^f) could leave
  GF(p).
- The multi-modular shortcuts are for characteristic 0 and are not used.
- These kernels serve Trager's general torsion at a prime of degree f of the
  residue field (`src/internal/trager/TorsionGeneral.m`, `residuePrimeModP`). They
  are selected there by `tragerOption["NativeGFq"]`; the package routines are the
  reference.

```
In[1]:= FLINT`PolynomialHermiteForm[{{x + s, 1}, {x^2, s x}}, x, Modulus -> 7, Extension -> {s, s^2 + 1}]
Out[1]= {{1, 6 s + x + 6 s x}, {0, 4 x + 4 s x + x^2}}
```

The parameter fields are the reusable C library `src/poly/ffield/`. `ff_fnx.c` is
the field Q(p)[t]/(μ) as a FLINT generic ring; FLINT's polynomial and matrix
algorithms run over it unchanged. `ff_expr.c` converts expressions to and from it.
A denominator may involve only the parameters. Over Q(θ)(p) the `"Denominator"`
of a Hermite form must lie over Q(p), and its common factors with the entries are
taken over Q(p), as in Trager's `fieldFn`. Each coefficient of a power of `x` is
returned as one fraction (`Together`). Such forms are equal by value: compare them
by the difference, not with `===`.

Results are expanded polynomials in canonical form. A call stays unevaluated when
it is out of scope: an entry that is not a polynomial in `x` (and `t`), a ragged or
empty matrix, a rank-deficient module, a non-prime or oversized modulus, a reducible
μ, or an unknown option. These routines are the kernels of the divisor-class
arithmetic of `Integrate[f, x, Method -> "Trager"]` (`src/internal/trager/`). The
package's own routines stay as the reference and fallback, selected by
`tragerOption["NativeKernels"]`.

## FLINT`PolynomialHermiteForm

`` FLINT`PolynomialHermiteForm[m, x, opts] `` gives the Hermite normal form of the
K[x]-module spanned by the rows of `m`. The form is upper triangular with monic
pivots, every entry above a pivot has lower degree than the pivot, and zero rows are
dropped. The module must have full column rank. The form is unique, so it identifies
the module.

| option | effect |
|---|---|
| `"DeterminantMultiple" -> D` | `D` is a multiple of the determinant of the module, so the module contains `D K[x]^n`; the rows `D e_k` are adjoined and entries are reduced modulo `D` during the elimination, which bounds their degrees. A constant `D` is ignored. |
| `"Products" -> {gens, table}` | the module spanned by the products `r g` (`r` a row of `m`, `g` in `gens`) in the K[x]-algebra with basis `w_0..w_(n-1)` and `w_i w_j = f w_k`, `table[[i+1, j+1]] = {k, f}`: an ideal product formed inside the kernel. |
| `"Denominator" -> den` | the fractional module `m/den` in lowest terms: returns `{H, den'}` with every factor of `den` *over the prime field* that divides all entries removed, and `den'` monic. Over Q(θ) a factor of `den` that splits over Q(θ) is not removed piecemeal. |
| `"Modular" -> True` (default) or `False` | with `"DeterminantMultiple"`, over Q, Q(θ), and Q(θ)(p) when no entry involves a parameter: the form is computed by the certified multi-modular kernel (below). `False` forces the direct elimination (tests). |

**The multi-modular form (v0.6570).** Modulo `D` the direct elimination bounds the
degrees of the entries but not the heights of their rational coefficients: the
extended-gcd cofactors grow. A 9 × 3 matrix of degree 21 over Q(ω) took 27 s,
although the form itself has coefficients below 10¹². The kernel
(`src/poly/ffield/ff_hnf.c` on the driver `ff_modular.c`) works as follows.
- It computes the form over the finite fields F_p[t]/(f), for 62-bit primes p and
  each irreducible factor f of μ mod p.
- It combines the images by the polynomial and integer CRT and lifts them by
  rational reconstruction. The number of primes follows the height of the *result*.
- It certifies the candidate exactly before returning it. With L′ = span(rows) +
  D K[x]ⁿ, the checks are:
  - the candidate H has Hermite shape;
  - every row and every D e_k reduces to 0 by H, so L′ ⊆ L(H);
  - the diagonal degrees of H equal those of an image of L′.

  A rank only drops modulo (p, f), so deg det L′ ≤ deg det of the image, which
  gives L(H) = L′. H is then the form by uniqueness.
- Without a certified candidate within 2000 primes, the direct elimination runs.

The 27 s call takes 7 ms. Forms are identical to the direct ones.

```mathematica
In[1]:= FLINT`PolynomialHermiteForm[{{x^2 + 1, x}, {x, 1 + x}}, x]
Out[1]= {{1, -x^2}, {0, 1 + x + x^3}}

In[2]:= FLINT`PolynomialHermiteForm[{{x^2 + t, t x}, {x, 1 + t}}, x, Extension -> {t, t^2 - 2}]
Out[2]= {{1, -1/2 t x}, {0, 2 + t + x^2}}

In[3]:= FLINT`PolynomialHermiteForm[{{x (x - 1), 0}, {0, x (x + 1)}}, x, "Denominator" -> x^2]
Out[3]= {{{-1 + x, 0}, {0, 1 + x}}, x}

In[4]:= FLINT`PolynomialHermiteForm[{{x^2 - a, x + 1/a}, {x, a x}}, x, "Parameters" -> {a}]
Out[4]= {{1, -1/a^2 - x/a + x^2}, {0, ((-1 - a^3) x)/a^2 - x^2/a + x^3}}
```

## FLINT`PolynomialDetAdjugate

`` FLINT`PolynomialDetAdjugate[m, x, opts] `` gives `{det, adj}` for a square
polynomial matrix over K[x], with `adj . m == det IdentityMatrix`. It takes the field
options and `"Products"` as above; with `"Products" -> {{h}, table}` applied to an
identity matrix, it gives the determinant (the norm) and adjugate of the
multiplication matrix of `h`.

Over Q and GF(p) (v0.7042) it uses FLINT's
specialised polynomial matrices (`fmpz_poly_mat`, `nmod_poly_mat`): the determinant
by evaluation and interpolation, and the adjugate as `±Ainv` from the fraction-free
inverse `Ainv/den` (`den = ±det`). Rational coefficients are cleared first (A = Az/D:
det A = det Az / Dⁿ, adj A = adj Az / Dⁿ⁻¹). On the 8 × 8 multiplication matrix of a
general curve this is 0.6 s instead of 3.3 s.

Over the other rings, Q(θ)[x], Q(params)[x] and GF(q)[x] (unreleased: fix C03), it is
fraction-free: the determinant, then `A X = den Id` by FFLU, then `adj = X det/den`, an
exact division. That is O(n³) ring operations, where the cofactor expansion it replaces
took n² minor determinants. On the 20 × 20 multiplication matrix of a two-term element
over Q(i)[x] it is 0.1 s instead of 4.5 s. A singular matrix, or an operation the ring
declines, takes the cofactor expansion. The determinant and the adjugate are unique, so
the answer does not depend on the route.

```mathematica
In[1]:= FLINT`PolynomialDetAdjugate[{{x^2 + 1, x}, {x, 1 + x}}, x]
Out[1]= {1 + x + x^3, {{1 + x, -x}, {-x, 1 + x^2}}}
```

## FLINT`PolynomialWeakPopovForm

`` FLINT`PolynomialWeakPopovForm[m, x, shifts, opts] `` reduces the rows of `m`
without changing the module they span, until their leading columns are distinct.
The leading column of a row is the one that maximises
`k Exponent[e_j, x] + shifts[[j]]`, with `k` set by `"DegreeScale" -> k`
(default 1); on a tie the first such column wins. While two rows share a leading
column, the first such pair is taken and the row with the greater key loses its
leading term to `x^s` times the other. The result therefore matches step for step
the package's `reducedRows`, which uses it for the Riemann–Roch reduction of divisor
classes.

```mathematica
In[1]:= FLINT`PolynomialWeakPopovForm[{{x, 1}, {1, x}}, x, {0, 5}, "DegreeScale" -> 2]
Out[1]= {{x, 1}, {1 - x^2, 0}}
```

**`"Modular" -> True`** (unreleased: nested_17-iv; default `False`). Over Q and Q(θ),
a square upper-triangular `m` with nonzero diagonal (a Hermite form) and
`"DegreeScale" -> 1` is reduced by the certified multi-modular kernel `ff_wpopov.c`.
The images over F_p[t]/(f) take the same steps as the direct reduction, so CRT and
rational reconstruction give the same form, and the number of primes follows the
height of the result. On the Hermite forms of Trager's general-curve ideals over a
degree-6 field the inputs have 400–900-digit coefficients and the forms below 100.
There, 7.5 s became 0.17 s, and 148 s became 1.0 s.
- **Certificate:** (a) the rows have pairwise distinct leading columns, with the keys
  of the images, so R is row reduced and deg det R = Σ keyᵢ − Σ shiftⱼ; (b) every row
  of R lies in the row module of `m`, by back substitution through the triangular
  `m`; (c) deg det R = Σ deg m_jj. Then R = U m with U polynomial, and det U is a
  nonzero constant, so R spans the same module.
- **When it declines:** the input is out of scope, or the prime budget runs out (2000
  primes, about 37000 digits). The direct reduction then runs.

## FLINT`PolynomialPrincipalRow

`` FLINT`PolynomialPrincipalRow[m, x, shifts, den, opts] `` (unreleased:
nested_17-iv) decides whether the row module of the square upper-triangular `m` over
K[x] (K = Q, or Q(θ) by `Extension -> {t, mu}`) has a nonzero element v with
`deg v_j + shifts_j <= deg den`. For the Hermite form of an ideal I = rows(m)/den over
an integral basis that is normal at infinity with these shifts (Trager's
`principalGenerator`), this asks whether the degree-0 divisor of I is principal.
- **`None`:** a weak Popov form of `m` modulo one prime P of K has every key above
  `deg den`. This is a proof, not a heuristic. P = (p, f) with mu squarefree mod p,
  every entry and `den` P-integral, and the diagonal of `m` and `den` keeping their
  degrees. Take such a v, made primitive at P (O_P is a DVR). Then c = v m⁻¹
  satisfies c det m = v adj m, and det m has a unit leading coefficient, so c is
  P-integral by Gauss's lemma. Hence v mod P = (c mod P)(m mod P) is a nonzero
  element of the reduced module with no larger degrees. By the predictable-degree
  property the keys of a reduced basis decide whether one exists.
- **`{i, v}`:** v is row i of `FLINT`PolynomialWeakPopovForm[m, x, shifts]`, the first
  row with key ≤ `deg den`. It is reconstructed alone from the images. The
  certificate is that v is nonzero, has that key and leading column, and lies in the
  row module (back substitution). v/den is then an element of I with no pole at
  infinity, so it generates the divisor.
- **Unevaluated:** anything else (the caller computes the full form).

Reconstructing only that row is what matters. On nested_17-iv the regular row of a 6 × 6
form over a degree-6 field has 19-digit coefficients, while the other rows reach 24690
digits. The full form took 988 s; the row takes 0.45 s.

```mathematica
In[1]:= FLINT`PolynomialPrincipalRow[{{x, 1}, {0, x}}, x, {0, 0}, x]
Out[1]= {1, {x, 1}}

In[2]:= FLINT`PolynomialPrincipalRow[{{x^2, 1}, {0, x^2}}, x, {0, 0}, x]
Out[2]= None
```

## FLINT`PolynomialPowerPrincipalRow

`` FLINT`PolynomialPowerPrincipalRow[m, x, {nmin, nmax}, shifts, den, table, opts] ``
(unreleased: nested_17-iv) finds the least n in `nmin..nmax` (`nmin >= 2`) for which
the ideal Iⁿ has an element regular at infinity. Here I = rows(m)/den, with `m` its
Hermite form, in the algebra whose structure constants are `table` (as for
`"Products"`). It returns `{n, v}`, where v is the first row of the weak Popov form of
HNF(Iⁿ) with key ≤ n deg den, so the element is v/denⁿ.

Neither HNF(Iⁿ) nor its form is computed over K:
- the search runs over one residue field at each of two primes, which must agree;
- v is reconstructed from images of the chain I → HNF(Iⁿ) (products and Hermite forms
  modulo det(m)ᵏ over F_p[t]/(f)) → weak Popov form → row.

That chain commutes with reduction at all but finitely many primes (canonical Hermite
forms, a fixed step sequence). At good primes v is the row the exact route finds.
- **Not certified:** v is only checked to be nonzero, regular, and in the row module
  of `m`. The caller must verify what it builds from v. Trager's no-frame
  small-multiples search checks the logarithmic part exactly, and reruns without the
  shortcut when that check fails.
- **`None`:** two primes show no such n. Trager reads this as a decline, never as a
  certificate.
- **Unevaluated:** out of scope.

On nested_17-iv, n = 3 over a degree-6 field takes 2.5 s. The exact powers took
47 s + 133 s, and their full forms another 988 s.

## FLINT`PolynomialQuotientRemainder

`` FLINT`PolynomialQuotientRemainder[a, b, x, opts] `` gives `{q, r}` with
`a == q b + r` and `Exponent[r, x] < Exponent[b, x]` over K[x].

```mathematica
In[1]:= FLINT`PolynomialQuotientRemainder[t^2 x, 1, x, Extension -> {t, t^2 - 2}]
Out[1]= {2 x, 0}
```

## FLINT`PolynomialExtendedGCD

`` FLINT`PolynomialExtendedGCD[a, b, x, opts] `` gives `{g, {s, t}}` with `g` the
monic gcd over K[x] and `s a + t b == g`, where `Exponent[s, x] < Exponent[b, x] -
Exponent[g, x]` and `Exponent[t, x] < Exponent[a, x] - Exponent[g, x]`.

The cofactors are unique under these bounds. So over Q, Q(θ) and parameter-free
inputs over Q(θ)(p), the answer is computed by the certified multi-modular kernel
`ff_xgcd.c`: images over F_p[t]/(f), CRT and rational reconstruction, as for the
Hermite form.
- **Certificate:** g is monic, g divides a and b, and `s a + t b == g`, checked
  exactly.
- **When it declines:** when a or b is zero, when a and b are both constant
  multiples of g (the cofactors are not unique), or when the prime budget is
  exhausted. Then FLINT's Euclidean xgcd runs. `"Modular" -> False` forces that
  path.
- **Speed:** a degree-22 pair over Q(ω) with 6100-digit cofactors goes from
  2.6 s to 0.165 s, and a degree-26 pair with 26,500-digit cofactors from 23 s
  to 1.3 s (PARI/GP: 0.39 s and 3.45 s).
- **Budget** (v0.6572): the prime budget follows a size estimate,
  (deg a + deg b) × (input height + 64) bits, with at least 2000 primes, and early
  termination still stops at the true size. The residues are combined by one
  product-tree CRT per reconstruction attempt. The certificate's identity is
  checked over Z[x, t] modulo μ with FLINT's integer multiplication.

```mathematica
In[1]:= FLINT`PolynomialExtendedGCD[x^2 - 2, x - t, x, Extension -> {t, t^2 - 2}]
Out[1]= {-t + x, {0, 1}}
```

## FLINT`PolynomialFieldGCD

`` FLINT`PolynomialFieldGCD[a, b, x, opts] `` gives the monic gcd over K[x], without
cofactors. Since v0.6572 it tries the certified multi-modular gcd (`ff_gcd_modular`,
`src/poly/ffield/ff_xgcd.c`) first, over Q, Q(θ) and parameter-free Q(θ)(p):
- **Images:** the monic gcd over each F_p[t]/(f), with the leading coefficients
  preserved.
- **Certificate:** g monic, with g | a and g | b by exact division over K. With
  the subresultant argument (an image gcd has degree ≥ deg gcd(a, b)), this
  proves g = gcd(a, b). A degree-0 image proves gcd = 1 on its own.
- **Speed:** a degree-48 pair over Q(√2 + √3) takes 2.2 ms, down from 27 ms (PARI:
  1.8 ms). Over Q(θ) it uses the certified modular algorithm of the field-gcd engine.
θ is first scaled to an algebraic integer when μ is not integral. The Euclidean gcd
over a number field is fraction-based, and its remainders' coefficients grow with
the field degree. With this kernel, the splitting field of degree 36 built for a
Trager residue polynomial took 14 s where the Euclidean route took 74 s.

```mathematica
In[1]:= FLINT`PolynomialFieldGCD[x^2 - 2, x^2 - t x, x, Extension -> {t, t^2 - 2}]
Out[1]= -t + x
```

## FLINT`PolynomialFieldResultant

`` FLINT`PolynomialFieldResultant[a, b, x, opts] `` (v0.7304) gives the resultant of `a` and `b` in K[x], an element of K. K and opts are as for `FLINT`PolynomialQuotientRemainder`: Q, GF(p) with `Modulus -> p`, or Q[t]/(μ) with `Extension -> {t, mu}`. The resultant of a zero polynomial is 0. Out-of-scope input stays unevaluated.

Over Q(θ) it is multimodular with a proven stopping bound (`pm_nf_modular_resultant`, `src/poly/flint_polymat.c`):
- **Integral form:** θ is scaled to the algebraic integer dθ, whose minimal polynomial μ_d is monic integral. The denominators of a and b are cleared, so r′ = Res(a′, b′) lies in Z[T]/(μ_d).
- **Images:** at primes where μ_d has n distinct roots and neither leading coefficient vanishes at any of them, the resultant is taken at each root (`nmod_poly_resultant`) and interpolated in T.
- **Bound:** the images are combined by CRT until the modulus exceeds 2C. Here C bounds the integer coordinates of r′: by Hadamard's inequality at each complex embedding, times the inverse Vandermonde of the conjugates (`arb`, rounded up).

If the modular route declines, `gr_poly_resultant` computes it. The Euclidean resultant over a number field has the fraction growth of the Euclidean gcd: x-degrees 75 and 26 over Q(√2) took 0.64 s with it, and 7 ms with this kernel. The Trager residue polynomial (`kResultant`, Field.m) uses it.

```mathematica
In[1]:= FLINT`PolynomialFieldResultant[2 x + t, x^2 - t, x, Extension -> {t, t^2 - 2}]
Out[1]= 2 - 4 t
```

## FLINT`FiniteFieldReduce

`` FLINT`FiniteFieldReduce[e, Modulus -> p] `` (unreleased: native finite-field
scalars) gives the polynomial expression `e` over GF(p): expanded, with every
coefficient in {0, ..., p - 1}. A rational coefficient maps through the inverse of its
denominator. With `Extension -> {t, mu}` it also reduces modulo mu(t), which gives the
canonical form over GF(p)[t]/(mu), with t-degree below deg mu. Every other symbol is a
variable.

It maps every leaf of `e` into GF(p) at once and forms the sums, products and powers
in an `nmod_mpoly`. With an extension, every product and power is also reduced modulo
the monic mu as it is formed, under the lex order with t first
(`src/poly/flint_ffreduce.c`; v0.7065). Both reductions are ring
homomorphisms, so the result is identical to
`PolynomialMod[PolynomialRemainder[e, mu, t], p]` on the expanded, reduced `e`. An
unexpanded product such as `Ep^8 f(N Y/Ep)` never grows coefficients over Q or powers
of t beyond deg mu.

The option `"Direct" -> False` keeps the former route: it reads `e` once into an
`fmpq_mpoly` over Q, reduces the coefficients afterwards and divides by mu once. It
gives the same result and serves as a differential oracle
(`tragerOption["DirectScalars"]`). A leaf whose denominator is divisible by p always
goes the former route, which still reduces when such denominators cancel over Q
(`x/7 + 7 (x/7) - x/7` modulo 7 is `x`).

These cases leave the call unevaluated:
- `e` is not a polynomial over Q in symbols (a radical, `I`, a `Root`, a real, a
  negative power);
- a denominator of the expanded `e` is divisible by p;
- p is not a word-size prime;
- mu is not a polynomial in t alone of positive degree with a leading coefficient
  prime to p.

mu need not be irreducible.

Trager's scalar reductions `kc` and `gfModQ` over GF(p) and GF(p^f) use it first
(`tragerOption["NativeScalars"]`). On the 21,300 `kc` calls of a Jacobian order search
over GF(7^2) it takes 0.90 s, where the package's route takes 5.9 s, with identical
results.

```mathematica
In[1]:= FLINT`FiniteFieldReduce[3/2 x^2 - 7 y + 1/3, Modulus -> 7]
Out[1]= 5 + 5 x^2

In[2]:= FLINT`FiniteFieldReduce[x + t^3, Modulus -> 5, Extension -> {t, 2 t^2 + 1}]
Out[2]= 2 t + x
```

## FLINT`PolynomialLinearSolve

`` FLINT`PolynomialLinearSolve[a, b, x, opts] `` (unreleased: integral-basis
optimisation) gives `{X, d}`: a polynomial matrix `X` and a nonzero polynomial `d`
with `a . X == d b`, for a square nonsingular `a` over K[x]. K is Q or GF(p)
(`Modulus -> p`). It uses FLINT's fraction-free solving (`fmpz_poly_mat_solve`,
`nmod_poly_mat_solve`; over Q the denominators of `a` and `b` are cleared and `d`
absorbs them). A singular `a`, and Q(θ), leave the call unevaluated.

Trager's `afDivide` divides two function-field elements with it: one right-hand side
instead of the determinant and adjugate of the multiplication matrix (2.06 s to
0.49 s on an 8 × 8 matrix whose determinant has degree 216).

```mathematica
In[1]:= FLINT`PolynomialLinearSolve[{{x, 1}, {1, x}}, {{1}, {0}}, x]
Out[1]= {{{x}, {-1}}, -1 + x^2}
```

## FLINT`PolynomialCharacteristicPolynomial

`` FLINT`PolynomialCharacteristicPolynomial[m, x, opts] `` (unreleased:
integral-basis optimisation) gives the coefficient list `{c_0, …, c_n}` of
`det(T IdentityMatrix[n] - m) = Σ c_k T^k` for a square polynomial matrix over K[x],
by Berkowitz's division-free algorithm over the ring K[x]. It takes the field
options above.

Trager's residue norm `Norm(Z D' - G)` of a general record is `det(Z D' Id - Mult(G))`
(the basis has w₀ = 1), i.e. `χ(Z D')` for this characteristic polynomial: a
univariate computation instead of a bivariate determinant (7.5 s to 0.5 s over Q, 2.7
s to 0.02 s mod 31, on an 8 × 8 record).

```mathematica
In[1]:= FLINT`PolynomialCharacteristicPolynomial[{{x, 1}, {2, x^2}}, x]
Out[1]= {-2 + x^3, -x - x^2, 1}
```

## FLINT`PolynomialReducedCoordinates

`` FLINT`PolynomialReducedCoordinates[r, shifts, v, x, opts] `` (unreleased:
integral-basis optimisation) gives the coordinates over K[x] of the rows of `v` on the
rows of the square matrix `r`. The rows of `r` must be reduced at infinity for the
column shifts: the leading coefficient vectors of the rows, taken where
`deg r_ij + shifts_j` is greatest, are independent over K. This is the form
`FLINT`PolynomialWeakPopovForm` and Trager's `normalizeAtInfinity` return.

By the predictable-degree property, `Σ p_i r_i` has key `max(deg p_i + key_i)` and
leading vector `Σ lc(p_i) N_i` over the rows that attain it. So the coordinates come
from division at infinity: `c = N(v) N⁻¹`, then `v -= Σ c_i x^(key(v) - key_i) r_i`,
until `v = 0`. Each step lowers the key. The call stays unevaluated when `r` is not
reduced, or when a row of `v` is not in the row module (a negative shift).

Trager's general record takes `W⁻¹` this way (the coordinates of `L y^j` on the
normalised rows). Its degree is small even when `det r` is large: degree 9 against
246 on a 6 × 6 basis over Q(√3), where the adjugate took 14 s.

```mathematica
In[1]:= FLINT`PolynomialReducedCoordinates[{{x, 1}, {0, x}}, {0, 0}, {{x^2, 2 x}}, x]
Out[1]= {{x, 1}}
```

## FLINT`PolynomialStructureConstants

`` FLINT`PolynomialStructureConstants[r, winv, gl, l, x, opts] `` (unreleased:
integral-basis optimisation) gives the structure constants `T` of the basis
`w_i = Σ_j r[[i, j]] y^(j-1) / l` of the curve `Σ_j gl[[j]] y^(j-1) = 0`:
`w_i w_j = Σ_k T[[i, j, k]] w_k`, with `T` polynomial in `x`.
- `gl[[-1]]` must be a nonzero constant (the curve monic in y up to a unit).
- `winv[[a]]` are the polynomial coordinates of `y^(a-1)` on the basis.

It forms `r_i r_j` in the power basis, reduces it modulo the curve, multiplies by
`winv`, and divides by `l²` exactly. It stays unevaluated when out of scope, or when a
division is not exact (the basis is not integral). This is Trager's general record
(`generalCurve`): 4 s of package arithmetic on a degree-6 curve over Q(√3).

```mathematica
In[1]:= FLINT`PolynomialStructureConstants[{{1, 0}, {0, 1}}, {{1, 0}, {0, 1}}, {-x^3 - 1, 0, 1}, 1, x]
Out[1]= {{{1, 0}, {0, 1}}, {{0, 1}, {1 + x^3, 0}}}
```

---

## Rigorous numerics

Numeric evaluation of the zeta family, computed to the precision of the argument
(machine precision for exact input) with FLINT's rigorous `acb` ball arithmetic
over the full complex plane and standard branch cuts.

## FLINT`Zeta

`` FLINT`Zeta[s] `` gives the numeric value of the Riemann zeta function at the
numeric argument `s` (real or complex), computed to the precision of `s`
(machine precision for exact `s`) via FLINT's rigorous `acb` arithmetic
(`acb_dirichlet_zeta`). Unevaluated for symbolic `s` or at the pole `s = 1`.

```mathematica
In[1]:= FLINT`Zeta[2]
Out[1]= 1.644934066848226

In[2]:= FLINT`Zeta[4]
Out[2]= 1.082323233711138
```

## FLINT`HurwitzZeta

`` FLINT`HurwitzZeta[s, a] `` gives the numeric value of the Hurwitz zeta
function via FLINT (`acb_dirichlet_hurwitz`), to the precision of the arguments.
Unevaluated for symbolic arguments or at a pole.

```mathematica
In[1]:= FLINT`HurwitzZeta[2, 1/2]
Out[1]= 4.934802200544679
```

## FLINT`PolyGamma

`` FLINT`PolyGamma[n, z] `` gives the numeric value of the `n`-th derivative of
the digamma function (`n = 0` is digamma) via FLINT (`acb_polygamma`), to the
precision of the arguments. Unevaluated for symbolic arguments or at a pole.

```mathematica
In[1]:= FLINT`PolyGamma[1, 2]
Out[1]= 0.6449340668482264
```

## FLINT`StieltjesGamma

`` FLINT`StieltjesGamma[n] `` and `` FLINT`StieltjesGamma[n, a] `` give the
numeric value of the `n`-th Stieltjes constant (generalized, at `a`) for a
non-negative integer `n`, via FLINT (`acb_dirichlet_stieltjes`). Unevaluated for
negative or non-integer `n`.

```mathematica
In[1]:= FLINT`StieltjesGamma[0]
Out[1]= 0.5772156649015329
```
