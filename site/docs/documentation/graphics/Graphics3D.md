# Graphics3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Graphics3D[primitives, opts...]`**

A symbolic 3D graphics object, as built by Plot3D\[\]. primitives is a (possibly nested) list of the same primitives Graphics\[\] uses (Polygon, Line, color directives, ...) but with 3-coordinate {x,y,z} points instead of 2-coordinate {x,y}. Rendered on demand by Show\[\] in an orbit-camera window: drag to rotate, scroll to zoom, right-drag to pan, R to reset, S to save a screenshot. Prints as -Graphics3D-.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Graphics3D[{Polygon[{{0,0,0}, {1,0,0}, {1,1,1}, {0,1,1}}]}]
Out[1]= -Graphics-
```

### Applications (10)

One face in space

```mathematica
In[2]:= Graphics3D[Polygon[{{0, 0, 0}, {1, 0, 0}, {0, 1, 1}}]]
Out[2]= -Graphics-
```

A helix

```mathematica
In[3]:= Graphics3D[{Blue, Line[Table[{Cos[t], Sin[t], t/6}, {t, 0., 18., 0.2}]]}]
Out[3]= -Graphics-
```

A cubic lattice of 27 points

```mathematica
In[4]:= Graphics3D[{Red, Point[Flatten[Table[{i, j, k}, {i, 0, 2}, {j, 0, 2}, {k, 0, 2}], 2]]}]
Out[4]= -Graphics-
```

The six faces of a unit cube

```mathematica
In[5]:= f = Tuples[{0, 1}, 3][[#]] & /@ {{1, 2, 4, 3}, {5, 6, 8, 7}, {1, 2, 6, 5}, {3, 4, 8, 7}, {1, 3, 7, 5}, {2, 4, 8, 6}}
Out[5]= {{{0, 0, 0}, {0, 0, 1}, {0, 1, 1}, {0, 1, 0}}, {{1, 0, 0}, {1, 0, 1}, {1, 1, 1}, {1, 1, 0}}, {{0, 0, 0}, {0, 0, 1}, {1, 0, 1}, {1, 0, 0}}, {{0, 1, 0}, {0, 1, 1}, {1, 1, 1}, {1, 1, 0}}, {{0, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 0, 0}}, {{0, 0, 1}, {0, 1, 1}, {1, 1, 1}, {1, 0, 1}}}
```

The cube

```mathematica
In[6]:= Graphics3D[{RGBColor[0.9, 0.6, 0.2], Map[Polygon, f]}]
Out[6]= -Graphics-
```

See-through, with a title

```mathematica
In[7]:= Graphics3D[{Opacity[0.4], Green, Map[Polygon, f]}, PlotLabel -> "cube"]
Out[7]= -Graphics-
```

Stretched along z

```mathematica
In[8]:= Graphics3D[Map[Polygon, f], BoxRatios -> {1, 1, 2}]
Out[8]= -Graphics-
```

Surface plots return Graphics3D objects

```mathematica
In[9]:= Head[Plot3D[x y, {x, 0, 1}, {y, 0, 1}]]
Out[9]= Graphics3D
```

The range on the three axes

```mathematica
In[10]:= AbsoluteOptions[Graphics3D[Line[{{0, 0, 0}, {1, 2, 3}}]], PlotRange]
Out[10]= {PlotRange -> {{0.0, 1.0}, {0.0, 2.0}, {0.0, 3.0}}}
```

A plane and its normal

```mathematica
In[11]:= Show[Plot3D[0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 5, MaxRecursion -> 0], Graphics3D[{Red, Line[{{0, 0, -1}, {0, 0, 1}}]}], PlotRange -> All]
Out[11]= -Graphics-
```

## Implementation notes

**Algorithm.** `Graphics3D` is an inert, protected head registered by `register_inert` in
`src/graphics/graphics_init.c`; its arguments evaluate and the object stays as data. When a result is
displayed in a window, `gfx3d_options_parse` in `src/graphics/render3d.c` reads the options and
`bake_node` walks the primitives once, turning every `Polygon` into a triangle fan with a normal and
every `Line` into segments. Lighting combines 30 percent ambient and 70 percent diffuse light. For
notebooks and web pages `graphics3d_to_plotly_json` in `graphics_json.c` writes a mesh, line and
marker trace for each style.

**Data structures.** The first argument is a primitive or nested list with the same scoping rules as in
`Graphics`; the rest are rules. The plot functions `Plot3D`, `ParametricPlot3D`, `ContourPlot3D` and
`RegionPlot3D` build the same object.

**Complexity / limits.** Linear in the number of primitives, which are converted once and not again when
the view turns. `BoxRatios` scales the three axes; without it the scene keeps its true proportions.
`AxesLabel`, `Boxed`, `ViewPoint` and `AspectRatio` are listed in `Options[Graphics3D]` but no renderer
reads them. There is no PDF output for three-dimensional scenes.

- `Protected`.
- Prints as `-Graphics3D-` (use `FullForm[]` to inspect the underlying
  expression).

**Attributes:** `Protected`.

## References

**See also:** [Polygon](../../graphics/Polygon/), [Line](../../graphics/Line/), [RGBColor](../../graphics/RGBColor/), [GrayLevel](../../graphics/GrayLevel/), [Hue](../../graphics/Hue/), [Opacity](../../graphics/Opacity/), [Graphics](../../graphics/Graphics/), [Plot3D](../../graphics/Plot3D/)

- Source: [`src/graphics/render3d.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render3d.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_implicit3d.c`](https://github.com/stblake/mathilda/blob/main/tests/test_implicit3d.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `AspectRatio` | `Automatic` | stored in the object; it has no effect on the picture |
| `Axes` | `False` | `True` draws axes with ticks (plot window) |
| `AxesLabel` | `None` | stored in the object; the labels are not drawn |
| `Background` | `None` | a colour behind the scene (plot window) |
| `Boxed` | `True` | stored in the object; it has no effect on the picture |
| `BoxRatios` | `Automatic` | `Automatic` keeps equal units on all axes, or `{rx, ry, rz}` for the shape of the box |
| `ImageSize` | `Automatic` | a width in pixels or `{width, height}` |
| `Lighting` | `Automatic` | `None` or `False` shows plain colours; any other value uses one light with shading (plot window) |
| `PlotLabel` | `None` | a title |
| `PlotRange` | `All` | `All`, `Automatic`, a number, `{zmin, zmax}` or a list of three ranges |
| `Ticks` | `Automatic` | `Automatic`, `None`, or `{x, y, z}` with `Automatic`, `None`, a list of positions or `{position, label}` pairs for each axis (plot window) |
| `ViewPoint` | `{1.3, -2.4, 2.}` | stored in the object; turn the scene with the mouse instead |

### Notes

`Graphics3D[prims, opts]` represents a three-dimensional scene made of `Polygon` and `Line`, with colours and
`Opacity` as directives. Notebook and web figures also draw `Point`. The result prints as `-Graphics-`. In
the plot window, drag to turn the scene and scroll to zoom.
