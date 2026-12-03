### Worked examples

```mathematica
In[1]:= c = AlgebraicCurve[y^2 - x^3 + x, {x, y}]; {AbelMap[c, {0, 0}, {1, 0}], AbelMap[c, {0, 0}, {-1, 0}], AbelMap[c, {1, 0}, {-1, 0}]}  (* between 2-torsion points the images are half-periods (here τ = i) *)
```

```mathematica
In[1]:= AbelMap[c, {0, 0}, {2, Sqrt[6]}, WorkingPrecision -> 30]  (* exact points, 30 digits *)
```

```mathematica
In[1]:= AbelMap[c, {2, Sqrt[6]}, {2, -Sqrt[6]}]  (* the sheet is fixed by y: the divisor (-P) - P maps to -2 times the previous image, modulo the lattice *)
```

```mathematica
In[1]:= AbelMap[c, {0, 0}, {2, Sqrt[6]}] + AbelMap[c, {2, Sqrt[6]}, {3, Sqrt[24]}] - AbelMap[c, {0, 0}, {3, Sqrt[24]}]  (* additivity of the path integral: a lattice vector, here 0 *)
```

```mathematica
In[1]:= AbelMap[c, {0, 0}, {2, Sqrt[6]}] + AbelMap[c, {0, 0}, {-1/2, -Sqrt[6]/4}]  (* the group law: (0,0), (2,√6), (-1/2,-√6/4) are collinear, so the images sum to minus the image of (0,0) from infinity, the half-period (1 + τ)/2 *)
```

```mathematica
In[1]:= e = AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]; Table[AbelMap[e, {0, 0}, P], {P, {{1, 0}, {-1, -1}, {2, -3}}}]  (* 37a1 with generator P = (0,0): 2P, 3P, 4P map to u, 2u, 3u modulo Z + τZ, τ = 0.818915 i *)
```

```mathematica
In[1]:= AbelMap[y^2 - x^5 + 1, {x, y}, {1, 0}, {2, Sqrt[31]}]  (* genus 2: a vector in C^2 / (Z^2 + Ω Z^2) *)
```

```mathematica
In[1]:= AbelMap[x^3 y + y^3 + x, {x, y}, {0, 0}, {1, Root[#^3 + # + 1 &, 1]}]  (* the Klein quartic, with a Root as coordinate and a base point over a branch point *)
```

```mathematica
In[1]:= SiegelTheta[c["RiemannMatrix"], AbelMap[c, {1, 0}, {-1, 0}]]  (* the image is ready for SiegelTheta, which vanishes at the half-period (1 + τ)/2 *)
```

```mathematica
In[1]:= AbelMap[y^2 - x^2 (x^3 - x + 1), {x, y}, {0, 0}, {1, 1}]  (* the node (0, 0) carries two places, so its image is undefined: ::sing *)
```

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
