### Worked examples

```mathematica
In[1]:= Graphics[Point[{0, 0}]]  (* a single point *)
In[1]:= Graphics[{Red, Point[Table[{k, Mod[k^2, 11]}, {k, 0, 10}]]}]  (* a list of points: the squares modulo 11 *)
In[1]:= Graphics[{Line[{{0, 0}, {1, 2}, {2, 1}}], Red, Point[{{0, 0}, {1, 2}, {2, 1}}]}]  (* marking the corners of a line *)
In[1]:= ListPlot[{1, 4, 9}][[1]]  (* ListPlot produces Point primitives *)
In[1]:= Graphics3D[{Blue, Point[Table[{Cos[t], Sin[t], t/10}, {t, 0., 12., 0.4}]]}]  (* points on a helix in three dimensions *)
In[1]:= AbsoluteOptions[Graphics[Point[{{1, 2}, {5, 3}}]], PlotRange]  (* points set the plot range by their coordinates *)
```

### Notes

`Point[{x, y}]` draws one point and `Point[{p1, p2, ...}]` draws many with one primitive, which is much
lighter than a separate `Point` for each. In `Graphics3D` the coordinates have three numbers.

`PointSize` or `AbsolutePointSize` sets the size in a window or a PDF file, and any colour directive
before the point sets its colour.
