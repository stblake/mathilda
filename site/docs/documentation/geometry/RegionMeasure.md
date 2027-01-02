# RegionMeasure

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RegionMeasure[reg]`**

gives the measure of a region: the area of a Polygon,

<details>
<summary>Notes</summary>

Disk or Annulus, the length of a Line or Circle.

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The area of a triangle

```mathematica
In[1]:= RegionMeasure[Polygon[{{0, 0}, {2, 0}, {0, 3}}]]
Out[1]= 3
```

A disk, an ellipse and the default annulus

```mathematica
In[2]:= {RegionMeasure[Disk[{0, 0}, 2]], RegionMeasure[Disk[{0, 0}, {1, 2}]], RegionMeasure[Annulus[]]}
Out[2]= {4 Pi, 2 Pi, 3/4 Pi}
```

One-dimensional regions measure their length

```mathematica
In[3]:= {RegionMeasure[Line[{{0, 0}, {3, 4}}]], RegionMeasure[Circle[{0, 0}, r]]}
Out[3]= {5, 2 Pi r}
```

A point set has the counting measure

```mathematica
In[4]:= RegionMeasure[Point[{{0, 0}, {1, 1}, {2, 2}}]]
Out[4]= 3
```

The measure in the region's own dimension

```mathematica
In[5]:= RegionMeasure[Line[{{0, 0}, {1, 0}}], 1]
Out[5]= 1
```

Any other dimension is left unevaluated

```mathematica
In[6]:= RegionMeasure[Line[{{0, 0}, {1, 0}}], 2]
Out[6]= RegionMeasure[Line[{{0, 0}, {1, 0}}], 2]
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

**Algorithm.** `builtin_regionmeasure` returns the measure of a region in its own dimension.
- **`Point`.** `gc_point_count` returns the counting measure: 1 for a single point, n for a list of n points.
- **`Polygon`, `Rectangle`, `Triangle`.** The measure is the evaluated `Area`.
- **`Line`, `Circle`.** The call is forwarded to `builtin_arclength`.
- **`Disk`, `Annulus`.** `gc_area_of` gives `Pi a b`, `Pi (r2^2 - r1^2)` or the sector forms.

The two-argument form `RegionMeasure[reg, d]` is accepted only when `d` equals the region's own dimension (`gc_measure_dim`): 0 for points, 1 for curves, 2 for planar regions. The measure is then evaluated with `gc_call_measure`. Any other `d` leaves the call unevaluated.

**Data structures.** No state of its own. It dispatches on the region's head and reuses the `Area` and `ArcLength` machinery and the `GcAnnulus` unpacking.

**Complexity / limits.** The cost is that of the underlying `Area` or `ArcLength` call. Regions without a measure rule here, such as `Ball[]`, stay unevaluated. There is no lower-dimensional measure of a higher-dimensional region (`RegionMeasure[Line[...], 2]` is unevaluated).

**Attributes:** `Protected`.

## References

**See also:** [Area](../../geometry/Area/), [Polygon](../../graphics/Polygon/), [Disk](../../geometry/Disk/), [Annulus](../../geometry/Annulus/), [ArcLength](../../geometry/ArcLength/), [Line](../../graphics/Line/), [Circle](../../graphics/Circle/), [Point](../../graphics/Point/)

- Source: [`src/geometry_curves.c`](https://github.com/stblake/mathilda/blob/main/src/geometry_curves.c)
- Specification: [`docs/spec/builtins/geometry.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/geometry.md)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_geometry.c)
- Tests: [`tests/test_nint_region.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nint_region.c)

## Notes & additional examples

### Notes

- The measure is the length of a `Line` or `Circle`, the area of a `Polygon`, `Rectangle`,
  `Triangle`, `Disk` or `Annulus`, and the number of points of a `Point`.
- `RegionMeasure[reg, d]` evaluates only when `d` equals the region's dimension.
- Regions with no measure rule, such as `Ball[]`, stay unevaluated.
- Attributes: `Protected`. See also: `ArcLength`, `Area`, `Perimeter`.
