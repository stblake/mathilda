# ArcLength

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcLength[Line[{p1, ..., pn}]]`**

gives the length of the polyline (any dimension).

**`ArcLength[Circle[c, r]]`**

gives 2 Pi r (an ellipse or an arc likewise).

**`ArcLength[{x1, ..., xn}, {t, a, b}]`**

gives the length of the parametrised curve.

**`ArcLength[f, {t, a, b}]`**

gives the length of the graph of f.

<details>
<summary>Notes</summary>

Exact ranges integrate exactly (an inert Integrate when no closed form is found); an inexact bound or WorkingPrecision -\> p integrates numerically. Point and Disk have Undefined arc length.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The sum of segment lengths

```mathematica
In[1]:= ArcLength[Line[{{0, 0}, {3, 4}, {3, 5}}]]
Out[1]= 6
```

Exact coordinates give an exact sum of roots

```mathematica
In[2]:= ArcLength[Line[{{0, 0}, {1, 1}, {2, 0}}]]
Out[2]= 2 Sqrt[2]
```

A packed machine polyline

```mathematica
In[3]:= pts = Table[{Cos[t], Sin[t]}, {t, 0., 2 Pi, 2 Pi/1000}];
```

Summed over the doubles directly, close to 2 Pi

```mathematica
In[4]:= ArcLength[Line[pts]]
Out[4]= 6.28317
```

A circle, an ellipse and an arc

```mathematica
In[5]:= {ArcLength[Circle[{0, 0}, 3]], ArcLength[Circle[{0, 0}, {1, 2}]], ArcLength[Circle[{0, 0}, 2, {0, Pi/3}]]}
Out[5]= {6 Pi, 8 EllipticE[3/4], 2/3 Pi}
```

A parametric curve, integrated exactly

```mathematica
In[6]:= ArcLength[{t, t^2}, {t, 0, 1}]
Out[6]= 1/4 (2 Sqrt[5] + ArcSinh[2])
```

One turn of a helix in 3D

```mathematica
In[7]:= ArcLength[{Cos[t], Sin[t], t}, {t, 0, 2 Pi}]
Out[7]= 2 Sqrt[2] Pi
```

The graph of a function; an inexact bound integrates numerically

```mathematica
In[8]:= ArcLength[t^2, {t, 0, 1.}]
Out[8]= 1.47894
```

A two-dimensional region has no length

```mathematica
In[9]:= ArcLength[Disk[]]
Out[9]= Undefined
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

**Algorithm.** `builtin_arclength` first separates a `WorkingPrecision` option (`gc_options`), then dispatches on the shape of its arguments.
- **`Line`.** `gc_line_length` unpacks a packed or `NDArray` point list to nested lists, so an int64 buffer stays exact. For a list of point lists it adds the pieces. With machine coordinates, `gc_line_machine` loads the points as a dense `double` matrix (`na_load_matrix`) and adds the segment lengths with an overflow-safe scaled sum of squares. No intermediate expressions are built. Exact coordinates go to `gc_line_exact`, which builds the exact sum of `Sqrt[Σ Δ²]`.
- **`Circle`.** `gc_circle_length` returns `2 Pi r` for a circle. For an ellipse, `gc_ellipse_perimeter` returns `4 b EllipticE[1 - a^2/b^2]`, with `b` the larger semi-axis. A circular arc is `r s`. An elliptical arc is `b (EllipticE[t2, m] - EllipticE[t1, m])`, and `gc_ellipe_phase` reduces a phase that is a multiple of `Pi/2` to complete integrals.
- **Parametric curve.** For `{x1[t], ...}` or a single `f[t]`, `gc_arclength_param` builds the squared speed with `D`, simplifies it, takes the root and simplifies again (`gc_speed`). It then calls `Quiet[Integrate[...]]`. When no closed form is found over a numeric range, or when a bound is inexact or `WorkingPrecision` is given, it falls back to `NIntegrate`. An infinite range is never handed to quadrature.
- **Other regions.** A `Point`, and any region of dimension 2 or more, returns `Undefined` (`gc_region_dim`).

**Data structures.** `Expr` trees for the symbolic paths. A row-major `double` buffer from `na_load_matrix` for the machine polyline.

**Complexity / limits.** The machine polyline is O(n·d) with no allocation per point. Exact polylines build n square roots. The parametric path costs whatever `Integrate` takes to succeed or give up. Over a numeric range with no closed form, the result is the machine `NIntegrate` value rather than an inert integral. A symbolic range keeps the inert `Integrate`.

**Attributes:** `Protected`.

## References

**See also:** [NIntegrate](../../numerical-calculus/NIntegrate/), [Integrate](../../calculus/Integrate/), [N](../../arithmetic/N/), [Disk](../../geometry/Disk/), [Annulus](../../geometry/Annulus/), [Polygon](../../graphics/Polygon/), [Rectangle](../../graphics/Rectangle/), [Protected](../../expression-information/Protected/)

- Source: [`src/geometry_curves.c`](https://github.com/stblake/mathilda/blob/main/src/geometry_curves.c)
- Specification: [`docs/spec/builtins/geometry.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/geometry.md)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_geometry.c)

## Notes & additional examples

### Notes

- A single function `f[t]` means its graph, so the integrand is `Sqrt[1 + f'(t)^2]`. A list
  `{x1[t], ..., xn[t]}` is a parametric curve in any dimension.
- The parametric forms try `Integrate` first. When it finds no closed form over a numeric
  range, the result is the `NIntegrate` value rather than an inert integral.
- `WorkingPrecision -> p` gives the length to `p` digits.
- `Point` and regions of dimension 2 or more (`Disk`, `Annulus`, `Polygon`, ...) give `Undefined`.
- Attributes: `Protected`. See also: `RegionMeasure`, `Perimeter`, `Area`.
