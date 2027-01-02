# AbelMap

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbelMap[c, P0, P]`**

gives the Abel-Jacobi image of the divisor P - P0 on the absolutely irreducible plane curve c of genus g \>= 1: the vector of the integrals from P0 to P of the normalised holomorphic differentials (A^-1 times those of HolomorphicDifferentials\[c\], so that their a-periods are the unit vectors), reduced modulo the period lattice Z^g + Omega Z^g of c\["RiemannMatrix"\] to the fundamental parallelotope. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}; P0 and P are points {x, y} of the curve (exact or numeric), the sheet being fixed by y; a point over a branch point (a ramification point, or an unramified sheet there) is allowed, and the leg near it is integrated in the local parameter x = b + (x\_m - b) s^e. A singular endpoint gives ::sing, a point off the curve ::pt. The path runs from P0 to the nearest workable vertex of the Voronoi path graph, along the lifted graph to a vertex near P on the sheet that continues to P, then to P; the integrals are Gauss-Legendre quadratures in ball arithmetic. Option WorkingPrecision as for PeriodMatrix. The result is a vector z for SiegelTheta\[Omega, z\]. Corresponds to Maple's algcurves\[AbelMap\].

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Between 2-torsion points the images are half-periods (here τ = i)

```mathematica
In[1]:= c = AlgebraicCurve[y^2 - x^3 + x, {x, y}]; {AbelMap[c, {0, 0}, {1, 0}], AbelMap[c, {0, 0}, {-1, 0}], AbelMap[c, {1, 0}, {-1, 0}]}
Out[1]= {{0.5}, {0.5*I}, {-0.5 - 0.5*I}}
```

Exact points, 30 digits

```mathematica
In[2]:= AbelMap[c, {0, 0}, {2, Sqrt[6]}, WorkingPrecision -> 30]
Out[2]= {0.500000000000000000000000000000 + 0.222757445091565615593298723326*I}
```

The sheet is fixed by y: the divisor (-P) - P maps to -2 times the previous image, modulo the lattice

```mathematica
In[3]:= AbelMap[c, {2, Sqrt[6]}, {2, -Sqrt[6]}]
Out[3]= {-0.445515*I}
```

Additivity of the path integral: a lattice vector, here 0

```mathematica
In[4]:= AbelMap[c, {0, 0}, {2, Sqrt[6]}] + AbelMap[c, {2, Sqrt[6]}, {3, Sqrt[24]}] - AbelMap[c, {0, 0}, {3, Sqrt[24]}]
Out[4]= {0.0}
```

The group law: (0,0), (2,√6), (-1/2,-√6/4) are collinear, so the images sum to minus the image of (0,0) from infinity, the half-period (1 + τ)/2

```mathematica
In[5]:= AbelMap[c, {0, 0}, {2, Sqrt[6]}] + AbelMap[c, {0, 0}, {-1/2, -Sqrt[6]/4}]
Out[5]= {0.5 + 0.5*I}
```

37a1 with generator P = (0,0): 2P, 3P, 4P map to u, 2u, 3u modulo Z + τZ, τ = 0.818915 i

```mathematica
In[6]:= e = AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]; Table[AbelMap[e, {0, 0}, P], {P, {{1, 0}, {-1, -1}, {2, -3}}}]
Out[6]= {{0.310541 + 0.409458*I}, {-0.378917}, {-0.0683759 + 0.409458*I}}
```

Genus 2: a vector in C^2 / (Z^2 + Ω Z^2)

```mathematica
In[7]:= AbelMap[y^2 - x^5 + 1, {x, y}, {1, 0}, {2, Sqrt[31]}]
Out[7]= {-0.0961231*I, 0.222229 + 0.0480616*I}
```

The Klein quartic, with a Root as coordinate and a base point over a branch point

```mathematica
In[8]:= AbelMap[x^3 y + y^3 + x, {x, y}, {0, 0}, {1, Root[#^3 + # + 1 &, 1]}]
Out[8]= {-0.352885 + 0.201947*I, 0.230512 - 0.0739481*I, 0.0907079 - 0.139967*I}
```

The image is ready for SiegelTheta, which vanishes at the half-period (1 + τ)/2

```mathematica
In[9]:= SiegelTheta[c["RiemannMatrix"], AbelMap[c, {1, 0}, {-1, 0}]]
Out[9]= 0.0
```

The node (0, 0) carries two places, so its image is undefined: ::sing

```mathematica
In[10]:= AbelMap[y^2 - x^2 (x^3 - x + 1), {x, y}, {0, 0}, {1, 1}]
Out[10]= AbelMap[-x^2 (1 - x + x^3) + y^2, {x, y}, {0, 0}, {1, 1}]
```

## Implementation notes

**Algorithm.** `prop_abel` reads P₀ and P as `{x, y}`. `point_cd` numericalises each coordinate with `N[·, 30]` and rounds it to a double. It then gets the surface, cycles, A and Ω from `riemann_compute`, which is the same cached data as `PeriodMatrix`. `abel_attach` ties each endpoint to the path graph. It solves the fibre over x, picks the sheet whose root matches y (`::pt` if none does, `::sing` if two roots meet at a singular point), and tries Voronoi vertices nearest first until the sheets continue along the straight leg. The nearest vertex can lie behind a branch point. When x is itself a branch point and e sheets coalesce at y, as at a 2-torsion point, the part of the leg near x is integrated by `ram_piece` in the local parameter s with x = b + (x_m − b)s^e. There the integrand P/f_y · e(x_m − b)s^{e−1} is analytic at s = 0, and x_m lies a quarter of the way to the next branch point. The rest of the leg is an ordinary edge. A BFS in the lifted graph joins the two attachment nodes. `abel_leg_integral` and `edge_integrals` then integrate leg, graph path and reversed leg with the same piecewise Gauss–Legendre scheme as `PeriodMatrix`. The raw vector of integrals is normalised by solving A·z = ∫ω (`acb_mat_solve`), so the differentials have unit a-periods. It is then reduced to the fundamental parallelotope. The b-lattice coordinate n = round((Im Ω)⁻¹ Im z) is removed by z ← z − Ωn, and the real parts are rounded off (z ← z − m).

**Data structures.** An `AbelLeg` holds the attachment vertex, its sheet, the ramification data (`ram`, e, x_m) and the fibre at x_m in the vertex's sheet order. Integrals accumulate in an `acb` vector of length g at the working precision + 20 bits. `ac_acb_mat_trim` (with a unit floor) zeroes components below 2^−(¾ of the working bits), which are the noise of an exact 0 or ½.

**Complexity / limits.** The cost is one shortest path in the lifted graph plus the edge quadratures along it. Edges already integrated for the periods are not reused, because the Abel path can start anywhere. It takes milliseconds at machine precision and well under a second at 30 digits for small genus. The endpoint coordinates are only located in doubles. Their exact values are irrelevant once the sheet is identified, because the integrals are computed at the working precision from the vertex outwards. A singular endpoint, where several places lie over one point, has no well-defined image (`::sing`). Points must be affine, and the points at infinity cannot be used as base point. The docstring's remark "not over branch points" predates the local-parameter legs. Points over branch points are now supported.

- `Protected`. Corresponds to Maple's `algcurves[AbelMap]`.
- P0 and P are points {x, y} of the curve. The sheet is fixed by y.
- The path goes from P0 into the Voronoi path graph, along the lifted graph,
  and out to P.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- P. Molin, C. Neurohr, Computing period matrices and the Abel-Jacobi map of superelliptic curves, Math. Comp. 88 (2019) 847-888.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123.
- N. Bruin, J. Sijsling, A. Zotine, Numerical computation of endomorphism rings of Jacobians, ANTS XIII, Open Book Series 2 (2019); arXiv:1807.02605.
- Source: [`src/alg_curves/ac_riemann.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_riemann.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)

## Notes & additional examples

### Notes

- `AbelMap[c, P0, P]` is the Abel–Jacobi image of the divisor P − P0. It is the
  vector of ∫_{P0}^{P} of the normalised differentials A⁻¹ω, whose a-periods are
  the unit vectors. It is reduced modulo the lattice Zᵍ + ΩZᵍ, with
  Ω = `c["RiemannMatrix"]`, to the fundamental parallelotope: the real parts of
  the lattice coordinates lie in [−½, ½].
- The points are `{x, y}` lists of exact or numeric coordinates, and y picks the
  sheet. Points over branch points are supported, including ramified ones such
  as 2-torsion points. Near them the path is integrated in a local parameter.
  Singular points give `::sing`, points off the curve `::pt`, and genus 0
  `::genus`.
- The path runs from P0 to a nearby vertex of the Voronoi path graph, along the
  lifted graph, and out to P. The result is independent of the path modulo the
  lattice. `WorkingPrecision -> p` works as for `PeriodMatrix`.
- The image is the argument z of `SiegelTheta[Ω, z]`, for example in Riemann's
  vanishing theorem. In genus 1, multiplication on the elliptic curve becomes
  multiplication of z modulo the lattice.
- Attributes: `Protected`. Same as `c["AbelMap", P0, P]`. Corresponds to Maple's
  `algcurves[AbelMap]`.
- See also: `PeriodMatrix`, `HomologyBasis`, `SiegelTheta`, `CurveDivisor`,
  `HolomorphicDifferentials`.
