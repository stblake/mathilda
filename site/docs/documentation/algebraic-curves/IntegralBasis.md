# IntegralBasis

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IntegralBasis[c]`**

gives an integral basis of the function field of the plane curve c: a list of n functions b\_0 = 1, b\_1, ..., b\_(n-1) (n the degree of f in y) forming a basis, as a free module over Q\[x\], of the integral closure of Q\[x\] in Q(x)\[y\]/(f) -- the functions with no poles over the finite x-line. The curve c is an AlgebraicCurve\[f, {x, y}\] or AlgebraicCurve\[F, {x, y, z}\] object, or the two arguments f, {x, y}; f is a polynomial with rational coefficients, irreducible over the rationals. The basis is triangular, b\_d = (a^d y^d + lower powers of y) / D\_d(x) with D\_0 | D\_1 | ... and a = lc\_y(f) (y itself is integral only when f is monic in y; the computation runs in the monic model w = a y). Algorithm (van Hoeij 1994): b\_d starts as w b\_(d-1) and, for each prime p of Q\[x\] whose square divides the discriminant, is replaced by (b\_d + sum c\_i b\_i)/p, deg c\_i \< deg p, while some choice keeps it integral at every Puiseux branch over the roots of p -- an exact linear condition on the rational coefficients, written at one branch per Galois class (Duval's rational Newton-Puiseux over exact number fields). The result is certified by the Dedekind relation deg disc\_w = 2 sum deg D\_i + (ramification over the finite x-line), the ramification computed independently (::intern on a mismatch). Corresponds to Maple's algcurves\[integral\_basis\]. The same as c\["IntegralBasis"\].

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= IntegralBasis[y^3 - x^7, {x, y}]
Out[1]= {1, y/x^2, y^2/x^4}
```

### Applications (9)

The cusp: y/x = x^(1/2) is integral over Q[x]

```mathematica
In[2]:= IntegralBasis[y^2 - x^3, {x, y}]
Out[2]= {1, y/x}
```

A deeper singularity needs denominators up to x^5

```mathematica
In[3]:= IntegralBasis[(y^2 - x^3)^2 - x^7, {x, y}]
Out[3]= {1, y/x, y^2/x^3, (-x^3 y + y^3)/x^5}
```

The prime of Q[x] is x^2 - 2, treated as one Galois class

```mathematica
In[4]:= IntegralBasis[y^2 - (x^2 - 2)^3 (x - 1), {x, y}]
Out[4]= {1, y/(-2 + x^2)}
```

Two primes, x and x - 1, at once

```mathematica
In[5]:= IntegralBasis[y^4 - x^3 (x - 1)^2, {x, y}]
Out[5]= {1, y, y^2/(-x + x^2), y^3/(-x^2 + x^3)}
```

Not monic in y: y = x^(-1/2) has a pole at x = 0, but w = x y is integral

```mathematica
In[6]:= IntegralBasis[x y^2 - 1, {x, y}]
Out[6]= {1, x y}
```

The basis is reported in w = lc_y(f) y, here w = 3 x y

```mathematica
In[7]:= IntegralBasis[3 x y^2 - x^3 - 1, {x, y}]
Out[7]= {1, 3 x y}
```

{1, y} although the curve is singular at infinity: the basis sees only the finite x-line

```mathematica
In[8]:= IntegralBasis[y^2 - x^5 - 1, {x, y}]
Out[8]= {1, y}
```

On the branch y = x^(7/3) the basis is 1, x^(1/3), x^(2/3)

```mathematica
In[9]:= b = IntegralBasis[y^3 - x^7, {x, y}]; PowerExpand[b /. y -> x^(7/3)]
Out[9]= {1, x^(1/3), x^(2/3)}
```

The Dedekind relation: deg disc = 2 Sum deg D_i + finite ramification

```mathematica
In[10]:= {Exponent[Discriminant[y^3 - x^7, y], x], 2 (2 + 4) + 2}
Out[10]= {14, 14}
```

## Implementation notes

**Algorithm.** van Hoeij's method in the monic model. `monic_model` forms g(x, w) = a^(n−1) f(x, w/a), with a = lc_y(f), which is monic in w with integer coefficients. `prop_integral_basis` computes disc_w(g) (`ac_bpoly_disc_y`) and factors it over Q. Only the primes p with p² | disc can appear in a denominator. The basis is built triangular, one element at a time:

1. b_d starts as w·b_{d−1}, with numerator w·N_{d−1} and denominator D_{d−1}.
2. For each prime p with exponent ≥ 2 in the discriminant, `try_divide` asks whether some (b_d + Σ_{i<d} c_i(x) b_i)/p with deg c_i < deg p is still integral at every place over the roots of p. It repeats while the answer is yes, at most v_p(disc)/2 times.
3. Integrality is an exact linear condition. `ac_fibre_branches` enumerates the Duval branches x = α + γT^e, w = w(T) of g over the roots of p, one per Galois class. At each branch `step_branch` expands, as power series in T, the numerator N_d and the products x^t (D_d/D_i) N_i (the columns of the unknown rational coefficients of the c_i). It requires the combination to vanish to order e·k, where k = v_p(D_d) + 1. `acq_add_field_equation` writes each number-field equation as [F : Q] rational ones, so one branch per class suffices because the unknowns are rational. `acq_nullspace` solves the system. A null vector with a nonzero constant column gives the improved element, and its denominator becomes D_d·p.
4. Certificate (the Dedekind relation): deg disc_w(g) = 2 Σ deg D_i + Σ_{finite places}(e − 1). The right-hand ramification comes independently from `ac_finite_ramification`, the genus walk restricted to the finite x-line. A mismatch gives `::intern`.
5. The basis is reported in y by substituting w → a·y and dividing by D_d. The result is cached in `AC_SLOT_INTEGRAL_BASIS`.

**Data structures.** The basis is an `IBasis`: n numerators as `fmpq_mpoly` in (x, w) and n denominators as `fmpz_poly` in x, with D_0 | D_1 | …. Branch data arrive as `AcBranchData` over an `AcNF` number field. Series are `gr_poly` truncated at T^(e·k), and the linear conditions accumulate in an `AcQRows` (a dense row-major `fmpq` matrix with one column per unknown coefficient plus a constant column).

**Complexity / limits.** The cost is concentrated at the primes with p² | disc. Each division step costs one branch enumeration over p's residue fields and one rational nullspace of size (d·deg p + 1). A squarefree discriminant gives the power basis immediately. The basis is the maximal order over Q[x] only (integral over the finite x-line). Behaviour at x = ∞ is not normalised. Only a basis up to triangular unimodular change is determined, so other systems may print different but module-equal bases. The method uses no Hensel lifting or localisation in the style of Böhm–Decker–Laplagne–Pfister, and the Puiseux expansions are exact, not modular.

- `Protected`. Corresponds to Maple's `algcurves[integral_basis]`.
- The basis is triangular: b_d = (a^d y^d + …)/D_d with D₀ | D₁ | …, where
  a = lc_y(f). The computation runs in the monic model w = a·y.
- Algorithm (van Hoeij 1994):
  - b_d starts as w·b_{d−1}.
  - For each prime p of Q[x] with p² | disc, b_d is replaced by
    (b_d + Σ cᵢ bᵢ)/p, with deg cᵢ < deg p, while integrality at every
    Puiseux branch over the roots of p allows it.
  - Integrality is an exact linear condition, imposed at one branch per
    Galois class.
- Certificate: deg disc_w = 2 Σ deg D_i + the finite ramification, which is
  computed independently. A mismatch gives `::intern`.

**Attributes:** `Protected`.

## References

- M. van Hoeij, An algorithm for computing an integral basis in an algebraic function field, J. Symbolic Comput. 18(4) (1994) 353-363.
- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- J. Böhm, W. Decker, S. Laplagne, G. Pfister, Computing integral bases via localization and Hensel lifting, arXiv:1505.05054.
- Source: [`src/alg_curves/ac_intbasis.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_intbasis.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)
- Tests: [`tests/test_alg_curves_object.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_object.c)

## Notes & additional examples

### Notes

- The result b_0 = 1, b_1, …, b_{n−1} (n = deg_y f) is a basis of the integral
  closure of Q[x] in Q(x)[y]/(f), as a free Q[x]-module. These are the functions
  with no pole over any finite x. Poles over x = ∞ are not constrained.
- The basis is triangular: b_d = (w^d + lower powers of w)/D_d(x), with
  D_0 | D_1 | … | D_{n−1} and w = a·y, a = lc_y(f). The computation runs in the
  monic model g(x, w) = a^(n−1) f(x, w/a), in which w is integral. When f is
  monic in y, w = y. A basis is unique only up to triangular unimodular
  changes, so other systems may print a different but equivalent basis (equal
  as Q[x]-modules).
- Only the primes p of Q[x] with p² | disc_w(g) can occur in the denominators.
  A curve whose discriminant is squarefree gets {1, w, …, w^(n−1)} immediately.
- Certificate: deg disc_w(g) = 2 Σ deg D_i + Σ_{finite places}(e − 1), the
  Dedekind relation between the index and the discriminant. The ramification
  is computed independently by the genus walk. A mismatch gives `::intern`.
  `::fail` means the local computation could not complete.
- Irreducibility over Q is enough. The curve need not be absolutely
  irreducible.
- The same as `c["IntegralBasis"]`, cached on the curve. Corresponds to Maple's
  `algcurves[integral_basis]`. For the ring of integers of a number field see
  `NumberFieldIntegralBasis`.
- Attributes: `Protected`.
- See also: `PuiseuxSeries`, `HolomorphicDifferentials`,
  `AlgebraicCurveSingularities`, `NumberFieldIntegralBasis`.
