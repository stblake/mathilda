# HolomorphicDifferentials

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HolomorphicDifferentials[c]`**

gives a basis of the holomorphic differentials (differentials of the first kind) of the absolutely irreducible plane curve c, as a list of g rational functions P\_k(x, y)/f\_y(x, y), each to be multiplied by dx (g the genus, f the affine defining polynomial). The curve c is an AlgebraicCurve\[f, {x, y}\] or AlgebraicCurve\[F, {x, y, z}\] object, or the two arguments f, {x, y}; f is a polynomial with rational coefficients, irreducible over the algebraic closure (::absirr otherwise). Algorithm (Brill-Noether): the P\_k span the adjoint polynomials of degree \<= d - 3, d the total degree: at each singular point of the projective closure (affine, or on the line at infinity through the charts y = 1 and x = 1) and each branch through it, parametrized u = u0 + gamma T^e in the chart, P must satisfy the conductor condition v\_T(P) \>= v\_T(f\_v) - (e - 1). The branches come from Duval's rational Newton-Puiseux algorithm over exact number fields; the conditions are imposed at one branch per Galois class as exact rational linear equations, and the basis is the reduced nullspace (integral, primitive coefficients). The dimension is checked against AlgebraicCurveGenus (::intern on a mismatch). A genus-0 curve gives {}. Corresponds to Maple's algcurves\[differentials\]. The same as c\["HolomorphicDifferentials"\]; c\["AdjointPolynomials", m\] gives a basis of the adjoint polynomials of degree \<= m.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= HolomorphicDifferentials[x^3 y + y^3 + x, {x, y}]
Out[1]= {1/(x^3 + 3 y^2), x/(x^3 + 3 y^2), y/(x^3 + 3 y^2)}
```

### Applications (8)

Hyperelliptic genus 3: x^k dx/(2 y) for k < g

```mathematica
In[2]:= HolomorphicDifferentials[y^2 - x^7 - 1, {x, y}]
Out[2]= {1/(2 y), x/(2 y), x^2/(2 y)}
```

An even-degree model of genus 2 gives the same pattern

```mathematica
In[3]:= HolomorphicDifferentials[y^2 - x^6 - 1, {x, y}]
Out[3]= {1/(2 y), x/(2 y)}
```

A smooth plane quartic: every polynomial of degree at most 1 is adjoint, so the numerators are 1, x, y (the last cancels to 1/(4 y^2))

```mathematica
In[4]:= HolomorphicDifferentials[x^4 + y^4 - z^4, {x, y, z}]
Out[4]= {1/(4 y^3), x/(4 y^3), 1/(4 y^2)}
```

A singular septic of genus 2: the numerators satisfy the conductor conditions

```mathematica
In[5]:= HolomorphicDifferentials[y^3 + 2 x^3 y - x^7, {x, y}]
Out[5]= {(x y)/(2 x^3 + 3 y^2), x^3/(2 x^3 + 3 y^2)}
```

A quintic with a node: the numerators are the conics through the node

```mathematica
In[6]:= AlgebraicCurve[x^2 y^3 + x^3 y^2 + x^5 + y^5 + x y, {x, y}]["AdjointPolynomials", 2]
Out[6]= {x, y, x^2, x y, y^2}
```

Fermat curves: g = (n - 1)(n - 2)/2 differentials

```mathematica
In[7]:= Table[Length[HolomorphicDifferentials[x^n + y^n - 1, {x, y}]], {n, 3, 7}]
Out[7]= {1, 3, 6, 10, 15}
```

Genus 0: no holomorphic differentials

```mathematica
In[8]:= HolomorphicDifferentials[(x^2 + y^2)^3 - 4 x^2 y^2, {x, y}]
Out[8]= {}
```

The genus check behind it gives ::absirr

```mathematica
In[9]:= Check[HolomorphicDifferentials[x^2 + y^2, {x, y}], "not absolutely irreducible"]
Out[9]= "not absolutely irreducible"
```

## Implementation notes

**Algorithm.** Brill–Noether adjoints. `prop_differentials` reads the genus through the `"Genus"` property, which also enforces absolute irreducibility. Genus 0 returns `{}` at once. Otherwise `adjoint_space` lists the monomials x^i y^j of total degree ≤ d − 3 in graded order and collects linear conditions on their coefficients:

1. `ac_walk_singular_points` visits each Galois class of singular points of the projective closure: affine ones, and those on the line at infinity in the charts F(t, 1, z) and F(1, y, z). Smooth points impose no condition when deg P ≤ d − 3.
2. At each class, `diff_sing` takes the chart polynomial G and its derivative G_v. `ac_branches_at_point` then enumerates the Duval branches u = u0 + γT^e, v = v0 + v(T) at precision 2δ + R + 2 in T. This bound comes from v_T(G_v) ≤ Σ_i r_i = 2δ + R, where r_i is a root's row of contact orders.
3. `diff_branch` evaluates G_v along the branch (`ac_series_eval_bpoly`), reads its valuation w, and imposes the conductor condition v_T(P_chart) ≥ w − (e − 1). P_chart is P homogenised to degree d − 3 and restricted to the chart. `ac_form_rows` writes the vanishing of the first w − (e − 1) series coefficients as rational rows (`acq_add_field_equation`, [F : Q] rows per field equation), so one branch per Galois class suffices.
4. `acq_nullspace` returns a basis of the solution space in reduced form with integral coefficients. Its dimension is checked against the genus (`::intern` on a mismatch). Each column becomes P_k, and the output is P_k/f_y with f_y = `ac_bpoly_deriv_y`. The list is cached in `AC_SLOT_DIFFERENTIALS`.

`c["AdjointPolynomials", m]` (`prop_adjoints`) runs the same conditions for any degree m, and the Riemann–Roch code reuses them through `ac_adjoint_conditions`.

**Data structures.** Monomials are two `slong` arrays (`mi`, `mj`) in graded order. The conditions accumulate in an `AcQRows`, a dense rational row matrix, which `acq_compress` can reduce to its RREF rows. The `DiffCtx` carries the current chart and G_v as an `ac_bpoly_t`. Branch series are `gr_poly` over the class's `AcNF` number field.

**Complexity / limits.** The cost is one singular-point walk plus one exact nullspace over Q with (d − 1)(d − 2)/2 columns and Σ(2δ_P) rows, counted with field degrees. That is small next to the genus walk for most curves (Fermat sextic: about 1 ms). The basis is not normalised: it is the reduced nullspace in the monomial basis. `PeriodMatrix` integrates exactly this basis over a homology basis, and `c["RiemannMatrix"]` gives the normalised Ω = A⁻¹B. Curves that are not absolutely irreducible give `::absirr` from the genus check, reported under `AlgebraicCurveGenus`.

- `Protected`. Corresponds to Maple's `algcurves[differentials]`.
- Brill–Noether: P runs over the adjoints of degree ≤ d − 3. At every branch
  of every singular point, affine or at infinity, P must satisfy the conductor
  condition v_T(P) ≥ v_T(f_v) − (e − 1). These are exact rational linear
  equations.
- The dimension is checked against the genus.
- `c["AdjointPolynomials", m]` gives a basis of the adjoints of degree ≤ m.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- J. Böhm, W. Decker, S. Laplagne, G. Pfister, Local to global algorithms for the Gorenstein adjoint ideal of a curve, arXiv:1505.05040.
- M. van Hoeij, Rational parametrizations of algebraic curves using a canonical divisor, J. Symbolic Comput. 23 (1997) 209-227.
- Source: [`src/alg_curves/ac_diff.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_diff.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)

## Notes & additional examples

### Notes

- Each entry P_k(x, y)/f_y(x, y) is a rational function. The differential is
  ω_k = P_k dx/f_y, so multiply by dx. Together the ω_k form a basis of the
  g-dimensional space of differentials of the first kind on the normalisation.
- Brill–Noether: P runs over the adjoint polynomials of degree ≤ d − 3, d the
  total degree. At every branch of every singular point of the projective
  closure, affine or at infinity, written as u = u0 + γ T^e in a chart where
  the curve is G(u, v) = 0, the adjoint condition is
  v_T(P) ≥ v_T(G_v) − (e − 1). Smooth points impose nothing once
  deg P ≤ d − 3.
- The conditions are exact rational linear equations, written at one branch
  per Galois class. The basis is the reduced nullspace, with integral,
  primitive coefficients, in the graded monomial order. It is a basis, not a
  normalised one. `PeriodMatrix` integrates exactly this basis over a
  homology basis, and `c["RiemannMatrix"]` gives the normalised Ω = A⁻¹B.
- Certificate: the number of adjoints equals the genus from
  `AlgebraicCurveGenus`, or the call gives `::intern`.
- A curve that is not absolutely irreducible gives `::absirr`. The message is
  reported under `AlgebraicCurveGenus`, since it comes from the genus check.
- `c["AdjointPolynomials", m]` gives the adjoints of any degree m. For
  m ≥ d − 3 these are the adjoint forms that the Riemann–Roch computation
  uses.
- The same as `c["HolomorphicDifferentials"]`, cached on the curve.
  Corresponds to Maple's `algcurves[differentials]`.
- Attributes: `Protected`.
- See also: `AlgebraicCurveGenus`, `IntegralBasis`, `RiemannRochBasis`,
  `PeriodMatrix`.
