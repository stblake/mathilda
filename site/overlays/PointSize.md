### Worked examples

```mathematica
In[1]:= PointSize[Medium]  (* an inert directive; a named size stays as written *)
In[1]:= Export["/tmp/mathilda_PointSize.pdf", Graphics[{PointSize[0.05], Point[{0, 0}], PointSize[0.1], Point[{1, 0}]}]]  (* two points, the second twice as large, drawn to a PDF file *)
In[1]:= Cases[ListPlot[{1, 4, 9}, PlotStyle -> Directive[Red, PointSize[Large]]], _PointSize, Infinity]  (* as part of a plot style *)
In[1]:= AbsoluteOptions[Graphics[{PointSize[0.5], Point[{{0, 0}, {1, 2}}]}], PlotRange]  (* the size of a point does not change the plot range *)
```

### Notes

`PointSize[d]` draws points with diameter `d` times the width of the plot. `PointSize[Tiny]`, `Small`,
`Medium` and `Large` are fixed diameters of 2, 3, 5 and 8 points. `AbsolutePointSize[d]` gives the
diameter directly in points.

The size is used in the plot window and in PDF files. The web figures on these pages draw every point
with one fixed marker size.
