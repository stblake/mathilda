# MonodromyGroup

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MonodromyGroup[c]`**

gives the monodromy of the projection (x, y) -\> x of the plane curve c, as an Association: "BasePoint" -\> the base point x0 (a vertex of the path graph), "Sheets" -\> the n roots y of f(x0, y) in the order that numbers the sheets, "Monodromy" -\> {b -\> Cycles\[...\], ...}, the permutation of the sheets produced by continuing them once counterclockwise around each finite branch point b (a root of disc\_y(f) lc\_y(f), numerically). The curve c is an AlgebraicCurve object or the two arguments f, {x, y}. Paths: the Voronoi diagram of the branch points (with guard points on a large circle), so each loop runs along the boundary of the branch point's own Voronoi cell, joined to the base point by a tree path; analytic continuation uses Newton steps accepted only while every root moves less than a quarter of its distance to the others. The loop around b starts at the nearest vertex of b's own cell (the face of the path graph that winds once around b). Only the lifted path graph is built: no period integrals. The base point, sheets and branch points are machine numbers (labels: components below 10^-13 of the scale are 0); option WorkingPrecision is accepted for uniformity with PeriodMatrix and changes nothing, since the sheet permutations are discrete. Branch points closer than about 10^-10 relative to their size (a near-node) give ::path. Corresponds to Maple's algcurves\[monodromy\].

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]["RiemannMatrix"]
Out[1]= {{0.818915*I}}

In[2]:= AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["RiemannMatrix"]
Out[2]= {{0.125 + 0.992157*I, 0.25 - 0.661438*I, -0.625 + 0.330719*I}, {0.25 - 0.661438*I, 0.5 + 1.32288*I, 0.25 - 0.661438*I}, {-0.625 + 0.330719*I, 0.25 - 0.661438*I, -0.875 + 0.992157*I}}
```

### Applications (10)

A double cover: each finite branch point swaps the two sheets, and so does infinity

```mathematica
In[3]:= MonodromyGroup[y^2 - x^3 + x, {x, y}]
Out[3]= <|"BasePoint" -> -0.5 + 1.93863*I, "Sheets" -> {2.81403 - 1.38069*I, -2.81403 + 1.38069*I}, "Monodromy" -> {-1.0 -> Cycles[{{1, 2}}], 0.0 -> Cycles[{{1, 2}}], 1.0 -> Cycles[{{1, 2}}]}|>
```

The Fermat quartic: a cyclic cover, totally ramified over the four roots of x^4 + 1

```mathematica
In[4]:= m = MonodromyGroup[y^4 - x^4 - 1, {x, y}]; m["Monodromy"]
Out[4]= {-0.707107 + 0.707107*I -> Cycles[{{1, 2, 3, 4}}], -0.707107 - 0.707107*I -> Cycles[{{1, 2, 3, 4}}], 0.707107 + 0.707107*I -> Cycles[{{1, 2, 3, 4}}], 0.707107 - 0.707107*I -> Cycles[{{1, 2, 3, 4}}]}
```

The ramification sum Σ(e - 1) = 12 with nothing over infinity, so 2g - 2 = -2·4 + 12 and g = 3

```mathematica
In[5]:= Total[Map[Total[Length /@ First[#] - 1] &, m["Monodromy"][[All, 2]]]]
Out[5]= 12
```

The "Sheets" entries are the roots of f(x0, y), in the order that numbers them

```mathematica
In[6]:= Chop[(y^4 - x^4 - 1) /. {x -> m["BasePoint"], y -> #} & /@ m["Sheets"]]
Out[6]= {0, 0, 0, 0}
```

The monodromy group of the Galois cover y^4 = x^4 + 1 is Z/4

```mathematica
In[7]:= GroupOrder[PermutationGroup[m["Monodromy"][[All, 2]]]]
Out[7]= 4
```

The Klein quartic over the x-line: 8 branch points and group S3

```mathematica
In[8]:= k = MonodromyGroup[x^3 y + y^3 + x, {x, y}]; {Length[k["Monodromy"]], GroupOrder[PermutationGroup[k["Monodromy"][[All, 2]]]]}
Out[8]= {8, 6}
```

A superelliptic curve: 3-cycles, inverted at the double root x = 0

```mathematica
In[9]:= AlgebraicCurve[y^3 - x^4 + x^2, {x, y}]["MonodromyGroup"]["Monodromy"]
Out[9]= {-1.0 -> Cycles[{{1, 2, 3}}], 0.0 -> Cycles[{{1, 3, 2}}], 1.0 -> Cycles[{{1, 2, 3}}]}
```

The option WorkingPrecision is accepted but changes nothing: the permutations are discrete and the labels are machine numbers

```mathematica
In[10]:= MonodromyGroup[x^3 y + y^3 + x, {x, y}, WorkingPrecision -> 30] === MonodromyGroup[x^3 y + y^3 + x, {x, y}]
Out[10]= True
```

The node over x = 0 is an apparent branch point: the sheets meet there without ramifying

```mathematica
In[11]:= MonodromyGroup[y^2 - x^2 (x - 1) (x - 2) (x - 3), {x, y}]["Monodromy"]
Out[11]= {0.0 -> Cycles[{}], 1.0 -> Cycles[{{1, 2}}], 2.0 -> Cycles[{{1, 2}}], 3.0 -> Cycles[{{1, 2}}]}
```

Genus 0 is refused with ::genus

```mathematica
In[12]:= MonodromyGroup[y^2 - x^2 - 1, {x, y}]
Out[12]= MonodromyGroup[-1 - x^2 + y^2, {x, y}]
```

## Implementation notes

**Algorithm.** `prop_monodromy` calls `riemann_compute` with `need_periods = 0`, so only the lifted path graph is built, by `surface_build`, and no period is integrated. The steps are these.

1. **Branch points.** These are the roots of the squarefree part of disc_y(f)·lc_y(f). They are isolated by `arb_fmpz_poly_complex_roots` and rounded to doubles.
2. **Path graph.** Guard points, 12 + 2·nb of them (at most 60), are placed on a circle of radius 3R + 1 around the centroid. `vgraph_build` computes the Voronoi diagram of branch points and guard points, using brute-force Delaunay triangles with a translated, scale-relative incircle test. Each branch point then sits alone in a bounded cell, and every edge stays half a site distance away from the branch points.
3. **Sheets.** `fibre_roots` solves f(v, y) = 0 at every Voronoi vertex. `continue_segment` continues the n roots along each edge with an Euler predictor and a Newton corrector. A step is accepted only while each root moves less than a quarter of the current minimal root separation and the roots stay distinct. The step grows by 1.5 after an accepted step and halves after a rejected one. Matching the continued roots to the fibre at the far vertex gives a sheet permutation per edge. A match must be four times closer than the runner-up.
4. **Loops.** For each branch point b, the vertices are tried in order of distance until `face_about` finds the face of the planar graph that winds once counterclockwise about b. This face is the boundary of b's Voronoi cell, traversed with the interior on the left. The nearest vertex need not lie on b's own cell, because Voronoi cells can be long and thin. The loop is a BFS tree path from the base vertex 0, then once around the face, then back. Its monodromy is the composition of the edge permutations along it, converted by `ac_perm_to_cycles`.

**Data structures.** A `Surface` holds the double-precision curve, the Voronoi graph (`VGraph`: vertices, edges, and branch points as the first nb sites), the fibre `fib[v·n + s]`, the edge permutations `perm[e·n + s]`, and an angularly sorted rotation system `adj[v]`. It is cached on the curve (`ext[0]`) and shared with `HomologyBasis`, `PeriodMatrix` and `AbelMap`. Permutations are `uint32_t` arrays (`ac_perm_*`).

**Complexity / limits.** The Delaunay step is O(N⁴) in the number N of sites (branch points plus guards), which is fine for the few hundred branch points of plane curves of moderate degree. Continuation is adaptive, and each step costs O(n·d). Everything runs in double precision, so `WorkingPrecision` is accepted but has no effect, because a permutation is discrete. The separation heuristic is not certified. Kranich's ε-δ bound is the planned replacement. Branch points closer than about 10⁻¹⁰ relative to their size give `::path`. Genus 0 is refused with `::genus`, because the shared `riemann_compute` requires g ≥ 1. The monodromy at infinity is not reported.

- `Protected`. Correspond to Maple's `algcurves[monodromy]`,
  `algcurves[homology]` and `algcurves[periodmatrix]`.
- Paths (as in Bruin–Sijsling–Zotine and Sage's `RiemannSurface`): the
  Voronoi diagram of the branch points, with guard points on a large circle.
  - The sheets are continued along each Voronoi edge with step control: a
    root may move at most a quarter of its separation from the other roots.
  - Lifting the graph to the sheets gives a graph whose cycles generate H₁.
- Intersection numbers come from the planar rotation system. Integer
  symplectic Gram–Schmidt then gives a/b cycles.
- Periods are adaptive Gauss–Legendre quadratures in ball arithmetic at
  `WorkingPrecision` (MachinePrecision by default); results carry exactly the
  requested `Precision`. Each Voronoi edge is cut into pieces no longer than
  their distance to the nearest branch point, so the quadrature converges
  geometrically at any precision. Components below 2^−(¾ of the working bits)
  of the largest entry are returned as 0 (rounding noise of an exact 0).
- `MonodromyGroup` builds only the lifted path graph (no periods); its numbers
  are machine-precision labels, and `WorkingPrecision` does not change them.
- Limitation: branch points closer than about 10⁻¹⁰ relative to their size
  (a near-node such as (x − 1)(x − 1 − 10⁻¹²)(x + 1)) defeat the
  double-precision continuation and give `::path`.
- Ω is checked to be symmetric with Im Ω > 0 (`::riem` otherwise).
- Verified for genus 1 against `JInvariant` through the theta-constant formula
  for j(τ). Verified for genus 2 and the Klein quartic against closed forms.

**Attributes:** `Protected`.

## References

**See also:** [HomologyBasis](../../algebraic-curves/HomologyBasis/), [PeriodMatrix](../../algebraic-curves/PeriodMatrix/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [JInvariant](../../algebraic-curves/JInvariant/)

- N. Bruin, J. Sijsling, A. Zotine, Numerical computation of endomorphism rings of Jacobians, ANTS XIII, Open Book Series 2 (2019); arXiv:1807.02605.
- B. Deconinck, M. van Hoeij, Computing Riemann matrices of algebraic curves, Physica D 152-153 (2001) 28-46.
- S. Kranich, An epsilon-delta bound for plane algebraic curves and its use for certified homotopy continuation of systems of plane algebraic curves, arXiv:1505.03432.
- Source: [`src/alg_curves/ac_riemann.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_riemann.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)

## Notes & additional examples

### Notes

- The result is
  `<|"BasePoint" -> x0, "Sheets" -> {y1, ..., yn}, "Monodromy" -> {b -> Cycles[...], ...}|>`.
  It covers the projection (x, y) ↦ x of degree n = deg_y f. Sheet k is the k-th
  root in `"Sheets"`. The permutation attached to b comes from continuing the
  sheets once counterclockwise around b alone, along a loop based at x0.
- The branch points b are the roots of disc_y(f)·lc_y(f), as machine numbers.
  Components below 10⁻¹³ of the scale print as 0. Some of these points can be
  apparent: they are singular points of the plane model where the sheets meet
  but do not ramify, and their permutation is then the identity. The monodromy
  at ∞ is not listed.
- The loops run along the boundaries of the Voronoi cells of the branch points.
  The same path graph is used by `HomologyBasis`, `PeriodMatrix` and `AbelMap`,
  and it is cached on the curve.
- The continuation is a step-controlled Newton method (a root may move at most
  a quarter of its separation per step). It is not interval-certified. Branch
  points closer than about 10⁻¹⁰ relative to their size give `::path`.
- Genus-0 curves are refused (`::genus`), although their monodromy is defined.
- Attributes: `Protected`. Same as `c["MonodromyGroup"]`. Corresponds to Maple's
  `algcurves[monodromy]`.
- See also: `HomologyBasis`, `PeriodMatrix`, `AlgebraicCurveGenus`, `Cycles`,
  `PermutationGroup`.
