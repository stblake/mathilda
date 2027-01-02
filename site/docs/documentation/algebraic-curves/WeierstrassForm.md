# WeierstrassForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WeierstrassForm[c, {u, v}]`**

gives a short Weierstrass model of the genus-1 plane curve c: a list {v^2 == u^3 + A u + B, {u -\> U(x, y), v -\> V(x, y)}, {x -\> X(u, v), y -\> Y(u, v)}} with A, B rational, the forward birational map to the model and its inverse. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}; u, v are symbols. Option "Point" -\> {x0, y0} (or {x0, y0, z0}) fixes the rational place P sent to the point at infinity of the model; without it, points at infinity and affine points of small height are searched (::norat if none is found). Algorithm (van Hoeij 1995): u in L(2P) and v in L(3P) with poles of exact orders 2 and 3 at P; 1, u, v, u^2, uv, u^3, v^2 in the 6-dimensional L(6P) satisfy one linear relation, read off their exact Laurent coefficients at P of orders -6..0, which is a long Weierstrass equation; scaling (u, v) -\> (alpha delta u, alpha^2 delta v), completing the square and removing the u^2 term give the short form. The inverse x = (a(u) + b(u) v)/c(u) is the solution of a linear system on Laurent coefficients at P. Both maps are verified by substitution. Genus other than 1 gives ::genus. Corresponds to Maple's algcurves\[Weierstrassform\]. The same as c\["WeierstrassForm", {u, v}\].

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= JInvariant[y^2 + y - x^3 + x, {x, y}]
Out[1]= 110592/37
```

Selmer: no rational point

```mathematica
In[2]:= JInvariant[3 x^3 + 4 y^3 + 5, {x, y}]
Out[2]= 0
```

```mathematica
In[3]:= JInvariant[x^2 y^2 - x^2 - y^2 - 3, {x, y}]
Out[3]= 2048/3
```

### Applications (10)

The Fermat cubic, from a rational flex at infinity: j = 0

```mathematica
In[4]:= WeierstrassForm[x^3 + y^3 - 1, {x, y}, {u, v}]
Out[4]= {v^2 == -27/4 + u^3, {u -> 3/(x + y), v -> (9 x - 9 y)/(2 x + 2 y)}, {x -> (9 + 2 v)/(6 u), y -> (9 - 2 v)/(6 u)}}
```

Another rational place gives the same model with different maps

```mathematica
In[5]:= WeierstrassForm[x^3 + y^3 - 1, {x, y}, {u, v}, "Point" -> {1, 0}]
Out[5]= {v^2 == -27/4 + u^3, {u -> -(3 y)/(-1 + x), v -> (-9 - 9 x)/(-2 + 2 x)}, {x -> (27 + 2 u^3 - 18 v)/(-54 + 2 u^3), y -> (-27 u + 6 u v)/(-54 + 2 u^3)}}
```

A quartic with a tacnode at infinity (δ = 2), so genus 3 - 2 = 1

```mathematica
In[6]:= c = AlgebraicCurve[y^2 - x^4 - 1, {x, y}]; w = WeierstrassForm[c, {u, v}]
Out[6]= {v^2 == -4 u + u^3, {u -> -(2 x^2)/(1 + y), v -> -(4 x)/(1 + y)}, {x -> (2 v)/(-4 + u^2), y -> (-4 - u^2)/(-4 + u^2)}}
```

The forward map lands on the model, modulo the curve

```mathematica
In[7]:= PolynomialRemainder[Numerator[Together[(v^2 - u^3 + 4 u) /. w[[2]]]], y^2 - x^4 - 1, y]
Out[7]= 0
```

The inverse map lands on the curve, modulo the model

```mathematica
In[8]:= PolynomialRemainder[Numerator[Together[(y^2 - x^4 - 1) /. w[[3]]]], v^2 - u^3 + 4 u, v]
Out[8]= 0
```

A birational invariant: the model and the cubic (Aronhold invariants) give the same j

```mathematica
In[9]:= f = x^3 + y^3 + 2 x y - 1; {JInvariant[Subtract @@ First[WeierstrassForm[f, {x, y}, {u, v}]], {u, v}], JInvariant[f, {x, y}]}
Out[9]= {-89915392/6859, -89915392/6859}
```

The long form of 37a1 only needs its square completed

```mathematica
In[10]:= WeierstrassForm[y^2 + y - x^3 + x, {x, y}, {u, v}]
Out[10]= {v^2 == 1/4 - u + u^3, {u -> x, v -> 1/2 (1 + 2 y)}, {x -> u, y -> 1/2 (-1 + 2 v)}}
```

The property form on a curve object

```mathematica
In[11]:= AlgebraicCurve[y^2 x - x^3 - 1, {x, y}]["WeierstrassForm", {u, v}]
Out[11]= {v^2 == 1 + u^3, {u -> -2/(x + y), v -> (-3 x + y)/(x + y)}, {x -> (-1 + v)/(2 u), y -> (-3 - v)/(2 u)}}
```

Selmer's cubic has no rational point: ::norat; JInvariant still gives 0

```mathematica
In[12]:= WeierstrassForm[3 x^3 + 4 y^3 + 5, {x, y}, {u, v}]
Out[12]= WeierstrassForm[5 + 3 x^3 + 4 y^3, {x, y}, {u, v}]
```

Genus 2: ::genus

```mathematica
In[13]:= WeierstrassForm[y^2 - x^5 - 1, {x, y}, {u, v}]
Out[13]= WeierstrassForm[-1 - x^5 + y^2, {x, y}, {u, v}]
```

## Implementation notes

**Algorithm.** `prop_weierstrass` validates the target symbols `{u, v}` and calls `weierstrass`, which implements van Hoeij's method at a rational place. It requires geometric genus 1 (`::genus` otherwise). `chosen_place` fixes a rational place P, the same way as for `AlgebraicCurveParametrization`: the `"Point"` option, or a search of the points at infinity and then of affine points of small height. `rr_multiple` returns bases of L(2P) and L(3P). `pole_order` reads exact Laurent coefficients at P (`ac_place_laurent`) and picks u with a pole of order exactly 2 and v with a pole of order exactly 3. The seven functions 1, u, v, u², uv, u³, v² lie in the 6-dimensional space L(6P). `laurent_relations` finds their single linear relation as the nullspace of their Laurent coefficients of orders −6…0, solved exactly over Q (`acq_nullspace`). This gives a long Weierstrass equation c₀ + c₁u + c₂v + c₃u² + c₄uv + c₅u³ + c₆v² = 0. Scaling U = αδu and V = α²δv, with α = c₆ and δ = −c₅, makes it monic. Completing the square (b₂, b₄, b₆) and removing the U² term then gives v² = u³ + Au + B, with A = b₄ − b₂²/3 and B = b₆ − b₂b₄/3 + 2b₂³/27. `express_in_uv` computes the inverse map. It writes x (and then y) as (a(u) + b(u)v)/c(u) and solves for the coefficient vectors from a Laurent linear system at P, enlarging the degree bound until a solution with c ≠ 0 appears. Two substitution checks run before anything is returned. The forward images must satisfy the model modulo f, and f(X(u, v), Y(u, v)) must vanish modulo the model.

**Data structures.** Laurent expansions at P come as an `fmpq_mat_t` with one row per function and one column per order. The relation systems are exact rational row lists (`AcQRows`) that are reduced to a nullspace. The Riemann–Roch bases and the final maps are `Expr` rational functions in x, y (forward) and in u, v (inverse).

**Complexity / limits.** The work is two small Riemann–Roch computations (L(2P) and L(3P)), one 7-function nullspace, and two inverse systems of size about 3(N + 1), where N ≥ deg_x or deg_y of the curve. The cost is milliseconds for plane curves of low degree. A rational place is required. Selmer's cubic 3x³ + 4y³ + 5 = 0 has none, so it gives `::norat`, although `JInvariant` still answers point-free. The model is short but not minimal: there is no u → u/λ² and v → v/λ³ reduction to a minimal model, and that is an open item.

- `Protected`. Correspond to Maple's `algcurves[Weierstrassform]` and
  `algcurves[j_invariant]`.
- The Weierstrass form is built as follows:
  - u ∈ L(2P) and v ∈ L(3P);
  - the single linear relation among 1, u, v, u², uv, u³, v² in L(6P) is
    read off exact Laurent coefficients at P;
  - the long form is then made monic and short;
  - the inverse map comes from a Laurent linear system.
- Both maps are verified on the curve.
- `JInvariant` needs no rational point in three cases:
  - y² = quartic: the classical I and J invariants;
  - any curve of degree 2 in y (or in x), a y² + b y + c: the squarefree part of
    b² − 4ac is a cubic or quartic with the same j;
  - a plane cubic: the Aronhold invariants s, t from the Hessian pencil (with
    H = Hess(F), Hess(λF + μH) has λ²μ-coefficient s F and λμ²-coefficient
    t F − s H), and j = 1728·4a³/(4a³ + 27b²) with a = −s/576, b = t/41472.

  Otherwise it goes through `WeierstrassForm`, which needs a rational place.

**Attributes:** `Protected`.

## References

**See also:** [JInvariant](../../algebraic-curves/JInvariant/), [Protected](../../expression-information/Protected/)

- M. van Hoeij, An algorithm for computing the Weierstrass normal form, Proc. ISSAC '95, 90-95.
- F. Hess, Computing Riemann-Roch spaces in algebraic function fields and related topics, J. Symbolic Comput. 33 (2002) 425-445.
- Source: [`src/alg_curves/ac_forms.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_forms.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_forms.c)

## Notes & additional examples

### Notes

- The result is `{v^2 == u^3 + A u + B, {u -> U(x, y), v -> V(x, y)}, {x -> X(u, v), y -> Y(u, v)}}`
  with A and B rational. It gives the short model together with the forward
  birational map and its inverse.
- The rational place P used is sent to the point at infinity of the model: u has
  a double pole at P and v a triple pole. `"Point" -> {x0, y0}` (or projective
  `{x0, y0, z0}`) chooses it, and P must have a single branch. A translation on
  the curve, defined over Q, relates the models from two rational places. Their
  maps differ, A and B can change only by (A, B) → (λ⁴A, λ⁶B) with λ ∈ Q, and the
  j-invariant does not change.
- Both maps are verified by substitution before they are returned. The model is
  short but not minimal: it has no reduction u → u/λ², v → v/λ³.
- Messages: `::genus` (genus ≠ 1), `::norat` (no rational place found),
  `::pt` (an invalid `"Point"`), `::vars` (the target is not a pair of symbols),
  `::fail`.
- `JInvariant` needs no rational point for curves of degree 2 in a variable or
  for plane cubics. Use it when `WeierstrassForm` cannot find a place.
- Attributes: `Protected`. Same as `c["WeierstrassForm", {u, v}]`. Corresponds to
  Maple's `algcurves[Weierstrassform]`.
- See also: `JInvariant`, `RiemannRochBasis`, `CurveDivisor`, `PeriodMatrix`,
  `WeierstrassP`.
