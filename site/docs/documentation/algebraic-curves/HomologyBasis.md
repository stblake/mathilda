# HomologyBasis

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HomologyBasis[c]`**

gives a canonical homology basis a\_1, ..., a\_g, b\_1, ..., b\_g (a\_i.b\_j = delta\_ij, a\_i.a\_j = b\_i.b\_j = 0) of the Riemann surface of the absolutely irreducible plane curve c of genus g \>= 1, as an Association: "Cycles" -\> the fundamental cycles of the lifted path graph, each a closed list of {x, sheet} pairs (x a vertex of the Voronoi path graph, sheet the 1-based index of the root of f(x, y) in the order of the vertex's fibre), and "a" -\> {...}, "b" -\> {...}, the integer combinations of those cycles forming the basis. Algorithm: the cycles of the Voronoi graph lifted to the n sheets generate H\_1; their intersection numbers are read off the rotation system of the planar graph (at each vertex the change of side of one cycle relative to the other); integer symplectic Gram-Schmidt reduces the intersection form to the standard J. The rank of the form is checked to be 2g (::homol otherwise). Corresponds to Maple's algcurves\[homology\] (which uses the Tretkoff spanning tree instead).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]["RiemannMatrix"]
Out[1]= {{0.818915*I}}

In[2]:= AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["RiemannMatrix"]
Out[2]= {{0.125 + 0.992157*I, 0.25 - 0.661438*I, -0.625 + 0.330719*I}, {0.25 - 0.661438*I, 0.5 + 1.32288*I, 0.25 - 0.661438*I}, {-0.625 + 0.330719*I, 0.25 - 0.661438*I, -0.875 + 0.992157*I}}
```

### Applications (9)

The result is an Association

```mathematica
In[3]:= h = HomologyBasis[y^2 - x^3 + x, {x, y}]; Keys[h]
Out[3]= {"Cycles", "a", "b"}
```

Genus 1: one a-cycle and one b-cycle, each a single fundamental cycle of the lifted path graph

```mathematica
In[4]:= {h["a"], h["b"]}
Out[4]= {{{0, 0, 0, 1, 0}}, {{0, 1, 0, 0, 0}}}
```

Five fundamental cycles, closed walks of 16 to 18 steps; only two are needed for the basis

```mathematica
In[5]:= Length /@ h["Cycles"]
Out[5]= {17, 16, 16, 18, 16}
```

Each step is a Voronoi vertex x and a 1-based sheet index in the fibre over x

```mathematica
In[6]:= Take[h["Cycles"][[4]], 4]
Out[6]= {{-0.5 + 1.93863*I, 1}, {-0.5 - 1.96008*I, 1}, {-0.454414 - 1.97936*I, 1}, {0.249972 - 2.01541*I, 1}}
```

Every cycle is closed and visits both sheets

```mathematica
In[7]:= {AllTrue[h["Cycles"], First[#] == Last[#] &], Union[Flatten[h["Cycles"][[All, All, 2]]]]}
Out[7]= {True, {1, 2}}
```

The Klein quartic: 22 cycles, of which a 2g = 6 dimensional symplectic basis is extracted

```mathematica
In[8]:= k = HomologyBasis[x^3 y + y^3 + x, {x, y}]; {Length[k["Cycles"]], Dimensions[k["a"]], Dimensions[k["b"]]}
Out[8]= {22, {3, 22}, {3, 22}}
```

Basis cycles can be integer combinations of several fundamental cycles

```mathematica
In[9]:= k["a"][[3]]
Out[9]= {1, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0}
```

The property form; the number of a-cycles is the genus

```mathematica
In[10]:= Length[AlgebraicCurve[y^2 - x^5 + 1, {x, y}]["HomologyBasis"]["a"]]
Out[10]= 2
```

Genus 0 has no first homology: ::genus

```mathematica
In[11]:= HomologyBasis[y^2 - x^2 - 1, {x, y}]
Out[11]= HomologyBasis[-1 - x^2 + y^2, {x, y}]
```

## Implementation notes

**Algorithm.** `prop_homology` runs `riemann_compute` in full. The lifted Voronoi path graph comes from `surface_build`, as for `MonodromyGroup`. This graph has a node (v, s) for each vertex v and sheet s, and an edge for each Voronoi edge lifted through its sheet permutation. Its cycles generate H₁ of the compact Riemann surface. `fundamental_cycles` takes a BFS spanning tree from (vertex 0, sheet 0) and returns the closed walk of every non-tree edge, through the lowest common ancestor. Intersection numbers come from the rotation system of the planar graph. At each lifted node that two walks share, `side_of` says on which side of A's passage (left +1, right −1, along 0) B arrives and leaves, and `intersect2` accumulates (s₂ − s₁). The sum is twice A·B, and an odd total is rejected. `symplectic_basis` is an integer symplectic Gram–Schmidt on the intersection matrix K. It repeatedly picks a pair with pairing ±1, orients it so that a·b = +1, and projects the remaining vectors with v ← v − (v·b)a + (v·a)b. The result is a matrix T with T K Tᵀ = J. If the rank 2·(number of pairs) differs from 2g, the result is `::homol`. Because `HomologyBasis` asks for periods, the same call also builds Ω. If Im Ω comes out negative definite, the b-rows of T are negated, so the returned basis is exactly the one whose Riemann matrix passed the symmetric, Im Ω > 0 check.

**Data structures.** A `Walk` holds parallel arrays of vertices, sheets and edges. The cycle basis lives in an `fmpz_mat_t` T with 2g rows over all fundamental cycles: rows 1…g are a, rows g + 1…2g are b. The output prints each cycle as a closed list of `{x, sheet}` pairs, where x is a Voronoi vertex as a machine complex and the sheet is the 1-based index in that vertex's fibre order. `"a"` and `"b"` are the integer rows of T. Everything is cached on the curve with the `PeriodMatrix` data.

**Complexity / limits.** There are about n·(E − V) + 1 fundamental cycles (n sheets, E edges, V vertices). This number is far above 2g, because the guard points add many cycles that are trivial in homology, and those cycles get zero coefficients. The intersection matrix costs O(m²·L²) in the number m and length L of the cycles. Symplectic reduction is O(g·m²) in exact integers. As with Maple's Tretkoff spanning tree, the result is a canonical basis, but not a unique one. Any symplectic change of basis is equally valid, and `SiegelReduce` shows the corresponding change of Ω. The limits of the path graph are those of `MonodromyGroup`.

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

**See also:** [MonodromyGroup](../../algebraic-curves/MonodromyGroup/), [PeriodMatrix](../../algebraic-curves/PeriodMatrix/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [JInvariant](../../algebraic-curves/JInvariant/)

- B. Deconinck, M. van Hoeij, Computing Riemann matrices of algebraic curves, Physica D 152-153 (2001) 28-46.
- C. L. Tretkoff, M. D. Tretkoff, Combinatorial group theory, Riemann surfaces and differential equations, Contemp. Math. 33 (1984) 467-519.
- N. Bruin, J. Sijsling, A. Zotine, Numerical computation of endomorphism rings of Jacobians, ANTS XIII, Open Book Series 2 (2019); arXiv:1807.02605.
- Source: [`src/alg_curves/ac_riemann.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_riemann.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)

## Notes & additional examples

### Notes

- The result is `<|"Cycles" -> {...}, "a" -> {...}, "b" -> {...}|>`. `"Cycles"` lists
  the fundamental cycles of a spanning tree of the lifted Voronoi path graph.
  Each one is a closed list of `{x, sheet}` pairs, where x is a vertex of the
  path graph (a machine complex) and sheet is the index of the root of f(x, y)
  in that vertex's fibre order. `"a"` and `"b"` are g × m integer matrices, and
  row i gives a_i (or b_i) as a combination of the m cycles.
- The basis is canonical: a_i · b_j = δ_ij and a_i · a_j = b_i · b_j = 0. The
  intersections are read off the rotation system of the planar path graph and
  reduced by integer symplectic Gram–Schmidt (`::homol` if the rank is not 2g).
- The orientation is fixed by the periods. If Ω = A⁻¹B would have a negative
  definite imaginary part, every b-cycle is negated. `PeriodMatrix` integrates
  exactly these cycles.
- Outputs are long. Inspect `Length[h["Cycles"]]`, `h["a"]` and `h["b"]` rather
  than the full Association. The cycles are geometric data (paths), not exact
  objects.
- `WorkingPrecision` is accepted, as for `PeriodMatrix`. The cycles themselves
  are computed in machine precision.
- Attributes: `Protected`. Same as `c["HomologyBasis"]`. Corresponds to Maple's
  `algcurves[homology]`, which uses a Tretkoff spanning tree instead of the
  Voronoi graph.
- See also: `MonodromyGroup`, `PeriodMatrix`, `AbelMap`, `SiegelReduce`.
