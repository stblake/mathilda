### Worked examples

```mathematica
In[1]:= Graphics3D[Polygon[{{0, 0, 0}, {1, 0, 0}, {0, 1, 1}}]]  (* one face in space *)
In[1]:= Graphics3D[{Blue, Line[Table[{Cos[t], Sin[t], t/6}, {t, 0., 18., 0.2}]]}]  (* a helix *)
In[1]:= Graphics3D[{Red, Point[Flatten[Table[{i, j, k}, {i, 0, 2}, {j, 0, 2}, {k, 0, 2}], 2]]}]  (* a cubic lattice of 27 points *)
```

```mathematica
In[1]:= f = Tuples[{0, 1}, 3][[#]] & /@ {{1, 2, 4, 3}, {5, 6, 8, 7}, {1, 2, 6, 5}, {3, 4, 8, 7}, {1, 3, 7, 5}, {2, 4, 8, 6}}  (* the six faces of a unit cube *)
In[1]:= Graphics3D[{RGBColor[0.9, 0.6, 0.2], Map[Polygon, f]}]  (* the cube *)
In[1]:= Graphics3D[{Opacity[0.4], Green, Map[Polygon, f]}, PlotLabel -> "cube"]  (* see-through, with a title *)
In[1]:= Graphics3D[Map[Polygon, f], BoxRatios -> {1, 1, 2}]  (* stretched along z *)
```

```mathematica
In[1]:= Head[Plot3D[x y, {x, 0, 1}, {y, 0, 1}]]  (* surface plots return Graphics3D objects *)
In[1]:= AbsoluteOptions[Graphics3D[Line[{{0, 0, 0}, {1, 2, 3}}]], PlotRange]  (* the range on the three axes *)
In[1]:= Show[Plot3D[0, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 5, MaxRecursion -> 0], Graphics3D[{Red, Line[{{0, 0, -1}, {0, 0, 1}}]}], PlotRange -> All]  (* a plane and its normal *)
```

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
