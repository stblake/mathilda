# RegionCentroid

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RegionCentroid[Polygon[{{x1, y1}, ...}]]`**

gives the centroid {cx, cy} of a simple 2D polygon with nonzero area. Exact coordinates give an exact result; Real coordinates give a machine-precision result. Disk and Annulus sectors, Rectangle, Triangle and multi-polygons are accepted.

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= RegionCentroid[Polygon[{{0, 0}, {1, 0}, {0, 1}}]]
Out[1]= {1/3, 1/3}

In[2]:= RegionCentroid[Polygon[{{0, 0}, {4, 0}, {4, 4}, {2, 1}, {0, 4}}]]
Out[2]= {2, 7/5}
```

### Applications (11)

The centroid of a right triangle; exact input gives an exact result

```mathematica
In[3]:= RegionCentroid[Polygon[{{0, 0}, {1, 0}, {0, 1}}]]
Out[3]= {1/3, 1/3}
```

A polygon that is not convex, weighted by area

```mathematica
In[4]:= RegionCentroid[Polygon[{{0, 0}, {4, 0}, {4, 4}, {2, 1}, {0, 4}}]]
Out[4]= {2, 7/5}
```

Approximate coordinates give an approximate result

```mathematica
In[5]:= RegionCentroid[Polygon[{{0., 0.}, {1., 0.}, {0., 1.}}]]
Out[5]= {0.333333, 0.333333}
```

Other region heads

```mathematica
In[6]:= RegionCentroid[Rectangle[{0, 0}, {2, 4}]]
Out[6]= {1, 2}
```

The upper half disk: height 4/(3 Pi)

```mathematica
In[7]:= RegionCentroid[Disk[{0, 0}, 1, {0, Pi}]]
Out[7]= {0, 4/(3 Pi)}
```

Two polygons: the larger one counts for more

```mathematica
In[8]:= RegionCentroid[Polygon[{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}, {{4, 0}, {6, 0}, {6, 1}, {4, 1}}}]]
Out[8]= {7/2, 1/2}
```

A plate with a rectangular hole

```mathematica
In[9]:= RegionCentroid[Polygon[{{0, 0}, {4, 0}, {4, 4}, {0, 4}} -> {{{2, 1}, {3, 1}, {3, 3}, {2, 3}}}]]
Out[9]= {27/14, 2}
```

Application: the balance point of an L-shaped plate

```mathematica
In[10]:= plate = Polygon[{{0, 0}, {6, 0}, {6, 1}, {1, 1}, {1, 5}, {0, 5}}]; RegionCentroid[plate]
Out[10]= {2, 3/2}
```

It lies outside the plate

```mathematica
In[11]:= RegionMember[plate, RegionCentroid[plate]]
Out[11]= False
```

The definition: the mean value of x over the triangle

```mathematica
In[12]:= Integrate[x, {x, 0, 1}, {y, 0, 1 - x}]/Area[Polygon[{{0, 0}, {1, 0}, {0, 1}}]]
Out[12]= 1/3
```

A polygon of zero area stays unevaluated

```mathematica
In[13]:= RegionCentroid[Polygon[{{0, 0}, {1, 1}, {2, 2}}]]
Out[13]= RegionCentroid[Polygon[{{0, 0}, {1, 1}, {2, 2}}]]
```

## Implementation notes

**Algorithm.** `builtin_region_centroid` tries three readers in turn. `geom_curved_centroid` (`geometry_curves.c`) answers `Disk` and `Annulus`: the center, or a closed formula for a sector. The polygon kernel `builtin_region_centroid_core` uses the shoelace sums: with `w_i = x_i y_(i+1) - x_(i+1) y_i` and `2A` the sum of the `w_i`, the centroid is `Sum (x_i + x_(i+1)) w_i/(6A)` and the same with `y`. `geom_region_extra` (`geometry_regions.c`) turns `Rectangle` and `Triangle` into polygons, adds several polygons weighted by area, subtracts holes, and handles exact coordinates that are not rational.

Rational coordinates are summed in exact arithmetic. Any machine number switches the whole sum to `double`.

**Data structures.** `GeomPoints` holds the vertices as GMP rationals and as doubles. Repeated neighbouring vertices are removed first (`geom_dedup_consecutive`).

**Complexity / limits.** Linear in the number of vertices. Fewer than three different vertices, or an area that is exactly zero, leave the call unevaluated. A polygon that crosses itself is summed with signed areas. `Protected`, not `Listable`.

**Attributes:** `Protected`.

## References

**See also:** [Polygon](../../graphics/Polygon/)

- Source: [`src/geometry.c`](https://github.com/stblake/mathilda/blob/main/src/geometry.c)
- Specification: [`docs/spec/builtins/geometry.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/geometry.md)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_geometry.c)

## Notes & additional examples

### Notes

`RegionCentroid[region]` gives the mean position of the points of a plane region. Supported regions are `Polygon` (also several polygons, or an outer polygon with holes as `outer -> {hole1, ...}`), `Rectangle`, `Triangle`, `Disk` and `Annulus`, with their sectors.

Exact coordinates give exact results, and one approximate coordinate makes the result approximate. A polygon with fewer than three different vertices, or with zero area, has no area centroid and stays unevaluated.

See also: `Area`, `RegionMember`, `Mean`.
