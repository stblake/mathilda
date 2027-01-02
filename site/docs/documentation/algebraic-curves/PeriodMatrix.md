# PeriodMatrix

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PeriodMatrix[c]`**

gives the g x 2g period matrix (A | B) of the absolutely irreducible plane curve c of genus g \>= 1: A\_jk and B\_jk are the integrals of the j-th holomorphic differential of HolomorphicDifferentials\[c\] along the cycles a\_k and b\_k of HomologyBasis\[c\]. c\["RiemannMatrix"\] gives the normalised Riemann matrix Omega = A^-1 B, symmetric with positive-definite imaginary part, ready for SiegelTheta and SiegelReduce. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}. Option WorkingPrecision -\> p (digits; default MachinePrecision) sets the accuracy, and the entries are returned with Precision p: each lifted path edge is cut into pieces no longer than their distance to the nearest branch point (so the quadrature converges geometrically even along an edge that passes close to a branch point), each piece is integrated by Gauss-Legendre quadrature in ball arithmetic with the number of nodes doubled until two rules agree to p digits relative to the integral, and the sheet at each node is refined by Newton. Components below 2^-(3/4 of the working bits) of the largest entry are rounding noise of an exact 0 and are returned as 0. The symmetry and positivity of Omega are checked (::riem otherwise), which certifies the cycles, the intersection numbers and the integrals together. Genus 0 gives ::genus. Corresponds to Maple's algcurves\[periodmatrix\].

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

Genus 1: one row (A | B) for the differential dx/(2y)

```mathematica
In[3]:= PeriodMatrix[y^2 - x^3 + x, {x, y}]
Out[3]= {{-2.62206*I, 2.62206}}
```

The B-period is the lemniscate constant ϖ, to 30 digits

```mathematica
In[4]:= {PeriodMatrix[y^2 - x^3 + x, {x, y}, WorkingPrecision -> 30][[1, 2]], N[Gamma[1/4]^2/(2 Sqrt[2 Pi]), 30]}
Out[4]= {2.62205755429211981046483958989, 2.62205755429211981046483958989}
```

Genus 2: a 2 × 4 matrix (A | B)

```mathematica
In[5]:= c = AlgebraicCurve[y^2 - x^5 + 1, {x, y}]; P = PeriodMatrix[c]
Out[5]= {{0.455444 + 1.40171*I, 0.910889, -1.92929 + 1.40171*I, 0.736924 - 0.535407*I}, {1.13231 - 0.82267*I, 2.26462, 0.267302 - 0.82267*I, -0.699805 + 2.15378*I}}
```

The "RiemannMatrix" property is Ω = A^-1 B

```mathematica
In[6]:= Chop[Inverse[P[[All, 1 ;; 2]]] . P[[All, 3 ;; 4]] - c["RiemannMatrix"]]
Out[6]= {{0, 0}, {0, 0}}
```

The certificate: Ω is symmetric and Im Ω is positive definite, here at 30 digits

```mathematica
In[7]:= W = c["RiemannMatrix", WorkingPrecision -> 30]; {Precision[W], Chop[W - Transpose[W]], Eigenvalues[Im[W]]}
Out[7]= {30.0, {{0, 0}, {0, 0}}, {1.66172234689467111303417140980, 0.464904673985428717419679832860}}
```

The automorphism (x, y) -> (ζ5 x, y) shows in Ω: an off-diagonal entry is a 5th root of unity

```mathematica
In[8]:= Chop[W[[1, 2]]^5 - 1]
Out[8]= 0
```

The period ratio τ of the elliptic curve 37a1

```mathematica
In[9]:= e = AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]; tau = e["RiemannMatrix", WorkingPrecision -> 30][[1, 1]]
Out[9]= 0.818915399106146445162493280839*I
```

J(τ) from theta constants equals the exact JInvariant 110592/37: the periods certify the algebra and vice versa

```mathematica
In[10]:= q = Exp[Pi I tau]; {32 (EllipticTheta[2, 0, q]^8 + EllipticTheta[3, 0, q]^8 + EllipticTheta[4, 0, q]^8)^3/(EllipticTheta[2, 0, q] EllipticTheta[3, 0, q] EllipticTheta[4, 0, q])^8, N[JInvariant[e], 30]}
Out[10]= {2988.97297297297297297297297297, 2988.97297297297297297297297297}
```

The Klein quartic: a closed-form entry 3√7/8

```mathematica
In[11]:= Im[AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["RiemannMatrix"][[1, 1]]] - 3 Sqrt[7.]/8
Out[11]= 0.0
```

Genus 0 has no periods: ::genus

```mathematica
In[12]:= PeriodMatrix[y^2 - x^2 - 1, {x, y}]
Out[12]= PeriodMatrix[-1 - x^2 + y^2, {x, y}]
```

## Implementation notes

**Algorithm.** `prop_period_matrix` and `prop_riemann_matrix` (the `"RiemannMatrix"` property) call `riemann_compute` at the working precision. `ac_working_precision` turns `WorkingPrecision -> p` into a bit width that includes the kernel's guard bits. Any p ≤ 15, and `MachinePrecision`, means 53 bits. The path graph and the canonical homology basis are built as in `HomologyBasis`. `perctx_build` takes the differentials ω_j = P_j dx/f_y from `HolomorphicDifferentials`, keeping the adjoint numerators exact and integral. `edge_integrals` integrates every lifted edge. `split_piece` first cuts the edge into pieces no longer than their distance to the nearest branch point. The Bernstein ellipse of each piece then has ρ ≥ 2 + √5, so N Gauss–Legendre nodes give about 2.1·N bits on every edge. `edge_piece` doubles N from 12 until two rules agree. At 53 bits everything runs in doubles: the integrands are evaluated in `DCurve` form, the sheets are continued from node to node with `continue_segment`, and the stopping test is relative 10⁻¹³. Above 53 bits it uses `acb` ball arithmetic. The sheet at each node is refined by Newton at full precision, and the agreement test is relative to the size of the integral. `gl_rule` caches the nodes and weights per (N, precision) from `arb_hypgeom_legendre_p_ui_root`. `memo_edge` memoises each lifted edge once, and `walk_integrals` adds them along a cycle, with reversed edges taken on the matching sheet with a minus sign. Then A = (∫_{a_k} ω_j) and B = (∫_{b_k} ω_j) are formed through the integer matrix T, and Ω = A⁻¹B (`acb_mat_inv`). Ω is certified twice. Im Ω must be positive definite (`arb_mat_cho`, and if −Im Ω is, b is negated instead), and Ω − Ωᵀ must vanish to half the working bits. Either failure gives `::riem`. `ac_acb_mat_trim` sets components below 2^−(¾·bits) of the largest entry to 0, because they are rounding noise of an exact zero.

**Data structures.** A `PerCtx` holds the integral adjoints (`ac_bpoly_struct`) with their double twins (`DCurve`) and f_y. `EdgeMemo` keeps an `acb` vector of g values per lifted edge. A `RiemannData` holds A, B, Ω (`acb_mat_t`), the cycles and T. It is cached in the curve's `ext[0]` slot with the precision it was computed at, so a later call at the same or lower precision returns immediately. The results are returned as Reals carrying exactly the requested `Precision`.

**Complexity / limits.** The cost is (number of lifted edges actually used) × (pieces per edge) × N nodes × (g + 1) polynomial evaluations, with N about bits/2.1 per piece. At machine precision the genus-10 Fermat sextic takes about 60 ms and a generic sextic about 140 ms. At 30 digits it is a few hundred ms for small genus. The continuation is double precision, so branch points closer than about 10⁻¹⁰ relative give `::path`. A quadrature that fails gives `::quad`, a homology rank mismatch `::homol`, and a non-Riemann Ω `::riem`. Genus 0 gives `::genus`.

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

**See also:** [MonodromyGroup](../../algebraic-curves/MonodromyGroup/), [HomologyBasis](../../algebraic-curves/HomologyBasis/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [JInvariant](../../algebraic-curves/JInvariant/)

- B. Deconinck, M. van Hoeij, Computing Riemann matrices of algebraic curves, Physica D 152-153 (2001) 28-46.
- N. Bruin, J. Sijsling, A. Zotine, Numerical computation of endomorphism rings of Jacobians, ANTS XIII, Open Book Series 2 (2019); arXiv:1807.02605.
- P. Molin, C. Neurohr, Computing period matrices and the Abel-Jacobi map of superelliptic curves, Math. Comp. 88 (2019) 847-888.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123.
- Source: [`src/alg_curves/ac_riemann.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_riemann.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)

## Notes & additional examples

### Notes

- `PeriodMatrix[c]` is the g × 2g matrix (A | B), with A_jk = ∮_{a_k} ω_j and
  B_jk = ∮_{b_k} ω_j. Here ω_j = P_j dx/f_y are the differentials of
  `HolomorphicDifferentials[c]`, not a normalised basis, and a_k, b_k are the
  cycles of `HomologyBasis[c]`.
- `c["RiemannMatrix"]` is Ω = A⁻¹B. This is the period matrix of the normalised
  differentials A⁻¹ω, which have unit a-periods. Ω is symmetric with Im Ω
  positive definite, and both properties are checked on every call (`::riem`
  otherwise). Together they certify the cycles, the intersection numbers and the
  integrals at once. Ω is ready for `SiegelTheta`, `SiegelReduce` and `AbelMap`.
  Ω is unique only up to Sp(2g, Z), through the choice of homology basis.
- `WorkingPrecision -> p` (digits, default `MachinePrecision`) sets the
  quadrature accuracy, and the entries come back with `Precision` p. Machine
  precision runs entirely in doubles. Higher precision uses ball arithmetic and
  Gauss–Legendre on edge pieces short enough for geometric convergence. Entries
  below 2^−(¾ of the working bits) of the largest are returned as exact-zero
  components.
- Ω is returned exactly symmetric: each pair of transposed entries is replaced
  by its average, which keeps the ball enclosure rigorous because the true Ω is
  symmetric. It can be passed straight to `SiegelTheta` and `SiegelReduce`.
- Results are cached on the curve per precision. Messages: `::genus`,
  `::path` (the continuation failed, as for a near-node), `::quad`, `::homol`,
  `::riem`, `::wprec`.
- Attributes: `Protected`. Same as `c["PeriodMatrix"]`. Corresponds to Maple's
  `algcurves[periodmatrix]`.
- See also: `HomologyBasis`, `HolomorphicDifferentials`, `AbelMap`,
  `SiegelTheta`, `SiegelReduce`, `JInvariant`.
