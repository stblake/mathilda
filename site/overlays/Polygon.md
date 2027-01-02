### Worked examples

```mathematica
In[1]:= Graphics[Polygon[{{0, 0}, {2, 0}, {1, 1.5}}]]  (* a filled triangle *)
In[1]:= Graphics[{Orange, Polygon[Table[{Cos[2. Pi k/6], Sin[2. Pi k/6]}, {k, 0, 5}]]}]  (* a regular hexagon *)
In[1]:= Graphics[{Red, Polygon[{{0, 0}, {1, 0}, {1, 1}, {0, 1}}], Blue, Polygon[{{1, 0}, {2, 0}, {2, 1}}]}]  (* each polygon takes the colour before it *)
In[1]:= Graphics3D[{Green, Polygon[{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}]}]  (* a triangle in space *)
In[1]:= Graphics3D[{RGBColor[0.3, 0.6, 0.9], Map[Polygon, {{{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}}, {{1, 1, 1}, {1, -1, -1}, {-1, -1, 1}}, {{1, 1, 1}, {-1, 1, -1}, {-1, -1, 1}}, {{1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}}}]}]  (* a tetrahedron from its four faces *)
In[1]:= Count[Plot3D[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5, MaxRecursion -> 0], _Polygon, Infinity]  (* a surface plot on a 5 by 5 grid has 4 by 4 faces *)
```

### Notes

`Polygon[{p1, ..., pn}]` fills the region with the given corners; the last corner is joined to the first.
In `Graphics3D` the corners have three coordinates and should lie in one plane.

Use convex polygons for the plot window: a polygon with an inward corner should be split into convex
pieces. Draw a `Line` through the corners to add an outline.
