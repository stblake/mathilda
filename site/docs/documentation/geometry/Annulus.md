# Annulus

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Annulus[{x, y}, {rin, rout}]`**

represents the closed annulus rin \<= |p - {x, y}| \<= rout.

**`Annulus[{x, y}, {rin, rout}, {t1, t2}]`**

represents the annular sector t1 \<= angle \<= t2.

**`Annulus[]`**

is Annulus\[{0, 0}, {1/2, 1}\]. Area, RegionMeasure, Perimeter,

<details>
<summary>Notes</summary>

RegionCentroid and RegionMember accept it.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The default unit annulus with inner radius 1/2

```mathematica
In[1]:= Annulus[]
Out[1]= Annulus[{0, 0}, {1/2, 1}]
```

The area is Pi (rout^2 - rin^2), exact or symbolic

```mathematica
In[2]:= {Area[Annulus[{0, 0}, {1, 2}]], Area[Annulus[{0, 0}, {r1, r2}]]}
Out[2]= {3 Pi, Pi (-r1^2 + r2^2)}
```

A quarter sector: two arcs plus two radial edges

```mathematica
In[3]:= {Area[Annulus[{0, 0}, {1, 2}, {0, Pi/2}]], Perimeter[Annulus[{0, 0}, {1, 2}, {0, Pi/2}]]}
Out[3]= {3/4 Pi, 2 + 3/2 Pi}
```

The centroid of a half annulus lies on its axis of symmetry

```mathematica
In[4]:= RegionCentroid[Annulus[{0, 0}, {1, 2}, {0, Pi}]]
Out[4]= {0, 28/(9 Pi)}
```

A symbolic point gives the membership condition

```mathematica
In[5]:= RegionMember[Annulus[], {x, y}]
Out[5]= Element[x | y, Reals] && 1/4 <= x^2 + y^2 <= 1
```

The radius is in range, but the angle is outside the sector

```mathematica
In[6]:= RegionMember[Annulus[{0, 0}, {1, 2}, {0, Pi/2}], {-1.5, 0}]
Out[6]= False
```

Radii out of order are sorted, and a span past a full turn counts once

```mathematica
In[7]:= {Area[Annulus[{0, 0}, {2, 1}]], Area[Annulus[{0, 0}, {1, 2}, {0, 4 Pi}]]}
Out[7]= {3 Pi, 3 Pi}
```

## Algorithm

geometry_curves.c -- ArcLength, RegionMeasure, and the curved regions Annulus / Disk / Circle for the geometry heads (src/geometry.c).

```text
  ArcLength[Line[{p1, ..., pn}]]          Sum |p_{i+1} - p_i| (any dimension;
                                          a list of point lists sums them)
  ArcLength[Circle[c, r]]                 2 Pi r; an ellipse Circle[c, {a, b}]
                                          4 max EllipticE[1 - (min/max)^2];
                                          an arc Circle[c, r, {t1, t2}] r (t2 - t1)
  ArcLength[{x1[t], ..., xn[t]}, {t, a, b}]   Int_a^b |c'(t)| dt
  ArcLength[f[t], {t, a, b}]              the graph: Int_a^b Sqrt[1 + f'(t)^2] dt
  ArcLength[Point[..]] / ArcLength[Disk[..]]  Undefined (no 1-D measure)
```

The parametric forms integrate the simplified speed |c'(t)|: exactly by Integrate when the range is exact (the closed form Simplify'd), numerically by NIntegrate when a bound is inexact or WorkingPrecision is given -- and

```text
also when Integrate finds no closed form over a numeric range.  That last
```

is a deliberate difference: the reference returns the inert Integrate[...] there, but N[] of an inert Integrate is no number in Mathilda, so the inert

```text
form would be a dead end.  A symbolic range keeps the inert integral.  A Line whose coordinates are machine
```

numbers sums hypot() over the doubles directly (a contour's thousands of segments never build an expression); exact coordinates give the exact sum of square roots; WorkingPrecision -> p gives N[sum, p].

```text
  Annulus[c, {r1, r2}]  (Annulus[] = Annulus[{0, 0}, {1/2, 1}])
  Annulus[c, {r1, r2}, {t1, t2}]  the annular sector
    Area / RegionMeasure   (t2 - t1)/2 (r2^2 - r1^2), Pi (r2^2 - r1^2) full
    Perimeter              2 Pi (r1 + r2) full; (t2 - t1)(r1 + r2) + 2 (r2 - r1)
    RegionCentroid         c (full annulus)
    RegionMember[A, p]     r1 <= |p - c| <= r2 (closed), and the angle of
                           p - c in [t1, t2] for a sector; a symbolic point
                           gives the condition (x | y) in Reals && r1^2 <=
                           (x - cx)^2 + (y - cy)^2 <= r2^2
  Disk[c, r] / Disk[c, {a, b}]: Area / RegionMeasure Pi r^2 / Pi a b.
  RegionMeasure of a Polygon is its Area, of a Line or Circle its ArcLength.
```

Numeric radii swapped out of order (Annulus[c, {2, 1}]) measure as the

```text
ordered annulus, as in the reference.  None of these is an element-wise
```

numeric map, so no NDArray / Compile surface (documented EXEMPT); the machine Line sum is the one buffer-shaped path and reads packed points directly.

## Implementation notes

**Algorithm.** `Annulus` is an inert region head. `builtin_annulus` only fills in defaults: `Annulus[]` becomes `Annulus[{0, 0}, {1/2, 1}]`, and `Annulus[c]` keeps the centre `c` with the same radii. Every other form stays as written. The measures live in the geometry heads of `src/geometry.c`, which call hooks in `src/geometry_curves.c`. `gc_annulus` unpacks the centre, the radii and an optional sector `{t1, t2}`, and swaps numeric radii that are out of order. `gc_annulus_area` returns `Pi (r2^2 - r1^2)`, or `s/2 (r2^2 - r1^2)` for a sector. `gc_annulus_perimeter` returns `2 Pi (r1 + r2)`, or `s (r1 + r2) + 2 (r2 - r1)` for a sector. `gc_sector_centroid` places the centroid of a sector along its mid-angle. `geom_curved_member` tests `r1 <= |p - c| <= r2` plus the sector angle, and returns a condition for a symbolic point. The span `s` comes from `gc_span`: `|t2 - t1|`, capped at `2 Pi` when the difference is numeric.

**Data structures.** A `GcAnnulus` struct of borrowed pointers `{c, r1, r2, t1, t2}` into the expression. Results are built as `Expr` trees and evaluated, and centroid coordinates are passed through `Simplify`.

**Complexity / limits.** Every measure is O(1) symbolic arithmetic. The centre must be a 2-element list, so the region is planar only. Symbolic radii are taken as given, assumed positive and ordered. The head is not an element-wise numeric map, so it has no `NDArray` or `Compile[]` surface. This is documented as exempt in the source header.

**Attributes:** `Protected`.

## References

**See also:** [Disk](../../geometry/Disk/), [Protected](../../expression-information/Protected/), [Area](../../geometry/Area/), [RegionMeasure](../../geometry/RegionMeasure/), [Perimeter](../../geometry/Perimeter/), [RegionCentroid](../../geometry/RegionCentroid/), [Pi](../../mathematical-constants/Pi/), [ArcLength](../../geometry/ArcLength/)

- Source: [`src/geometry_curves.c`](https://github.com/stblake/mathilda/blob/main/src/geometry_curves.c)
- Specification: [`docs/spec/builtins/geometry.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/geometry.md)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_geometry.c)
- Tests: [`tests/test_nint_region.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint_region.c)

## Notes & additional examples

### Notes

- `Annulus[c, {rin, rout}]` is the closed planar annulus, and `Annulus[c, {rin, rout}, {t1, t2}]`
  is the annular sector. `Annulus[]` and `Annulus[c]` use the radii `{1/2, 1}`.
- `Area`, `RegionMeasure`, `Perimeter`, `RegionCentroid` and `RegionMember` all accept it.
  `ArcLength` of an annulus is `Undefined`, because it is two-dimensional.
- The span of a sector is `|t2 - t1|`, capped at `2 Pi` when it is numeric, so a measure is
  never negative.
- Attributes: `Protected`.
- See also: `Disk`, `Circle`, `RegionMeasure`.
