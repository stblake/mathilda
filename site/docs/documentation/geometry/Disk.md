# Disk

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Disk[{x,y}, r]`**

A graphics primitive: a filled disk of radius r centered at {x,y}. Disk\[{x,y}\] takes radius 1 and Disk\[\] is the unit disk at the origin.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

A region: the disk of radius r

```mathematica
In[1]:= Area[Disk[{0, 0}, r]]
Out[1]= Pi r^2
```

Two radii make an ellipse

```mathematica
In[2]:= Area[Disk[{0, 0}, {a, b}]]
Out[2]= a b Pi
```

An angle range makes a sector

```mathematica
In[3]:= Area[Disk[{0, 0}, 2, {0, Pi/3}]]
Out[3]= 2/3 Pi
```

The half disk

```mathematica
In[4]:= {Perimeter[Disk[{0, 0}, 1, {0, Pi}]], RegionCentroid[Disk[{0, 0}, 1, {0, Pi}]]}
Out[4]= {2 + Pi, {0, 4/(3 Pi)}}
```

The boundary belongs to the disk

```mathematica
In[5]:= RegionMember[Disk[{1, 1}, 2], {{1, 2}, {1, 3}, {4, 4}}]
Out[5]= {True, True, False}
```

The condition for a symbolic point; Disk[] is the unit disk at the origin

```mathematica
In[6]:= RegionMember[Disk[], {x, y}]
Out[6]= Element[x | y, Reals] && x^2 + y^2 <= 1
```

Integration over the disk

```mathematica
In[7]:= Integrate[x^2 + y^2, Element[{x, y}, Disk[]]]
Out[7]= 1/2 Pi
```

The exact value is Pi (1 - E^-4)

```mathematica
In[8]:= NIntegrate[Exp[-x^2 - y^2], Element[{x, y}, Disk[{0, 0}, 2]]]
Out[8]= 3.08405
```

A disk as the constraint of an optimization

```mathematica
In[9]:= NMinimize[{x + y, Element[{x, y}, Disk[]]}, {x, y}]
Out[9]= {-1.41421, {x -> -0.707107, y -> -0.707107}}
```

A graphics primitive: a filled disk and a filled ellipse

```mathematica
In[10]:= Graphics[{Red, Disk[{0, 0}, 1], Blue, Disk[{2, 0}, {1, 1/2}]}]
Out[10]= -Graphics-
```

On its own it stays as written

```mathematica
In[11]:= Disk[{0, 0}, 3]
Out[11]= Disk[{0, 0}, 3]
```

## Implementation notes

**What it is.** `Disk` is an inert, `Protected` head registered in `src/graphics/graphics_init.c`. It has no evaluation rule; other functions read its arguments.

**Algorithm.** As a region it is handled in `src/geometry_curves.c`. `gc_disk_area` gives `Pi r^2`, `Pi a b` for an ellipse, and `s r^2/2` for a sector of angle `s`, where `s` is the size of the angle difference, at most `2 Pi`. `geom_curved_centroid` gives the center, or the sector formula `c + 2 r Sin[h]/(3 h) {Cos[m], Sin[m]}` with half angle `h` and middle angle `m`. `geom_curved_member` compares the squared distance from the center with the squared radius, scales an ellipse to the unit disk first, and for a symbolic point returns the inequality.

`NIntegrate` (`nint_region.c`) changes to polar coordinates, so the boundary is a coordinate line and a singularity at the center is removed. `Integrate`, `NMinimize` and the related optimizers turn the region into inequalities.

As a primitive it is drawn filled by `src/graphics/render.c` and written by `graphics_export.c` and `graphics_json.c`.

**Complexity / limits.** Constant work per call. A center that is not `{x, y}` or a radius that is not real leaves the measure functions unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [Annulus](../../geometry/Annulus/), [Protected](../../expression-information/Protected/), [Area](../../geometry/Area/), [RegionMeasure](../../geometry/RegionMeasure/), [Perimeter](../../geometry/Perimeter/), [RegionCentroid](../../geometry/RegionCentroid/), [Pi](../../mathematical-constants/Pi/), [ArcLength](../../geometry/ArcLength/)

- Source: [`src/geometry_curves.c`](https://github.com/stblake/mathilda/blob/main/src/geometry_curves.c)
- Specification: [`docs/spec/builtins/geometry.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/geometry.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_audit_geometry.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_geometry.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)

## Notes & additional examples

### Notes

`Disk` is a filled disk. It is used in two ways: as a primitive inside `Graphics`, and as a region in geometry, integration and optimization.

| form | meaning |
|---|---|
| `Disk[]` | unit disk at the origin |
| `Disk[{x, y}]` | unit disk at `{x, y}` |
| `Disk[{x, y}, r]` | disk of radius `r` |
| `Disk[{x, y}, {a, b}]` | ellipse with half axes `a` and `b` along the coordinate axes |
| `Disk[{x, y}, r, {t1, t2}]` | sector from angle `t1` to `t2`, in radians |

`Area`, `Perimeter`, `RegionMeasure`, `RegionCentroid` and `RegionMember` read it. A malformed disk, for example one with a center in three dimensions, stays unevaluated in them. `Circle` takes the same arguments and is only the boundary curve; `Ball` works in any dimension.
