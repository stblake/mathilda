### Worked examples

```mathematica
In[1]:= AbsolutePointSize[10]  (* an inert directive: a diameter of 10 points *)
In[1]:= Export["/tmp/mathilda_AbsolutePointSize.pdf", Graphics[Table[{AbsolutePointSize[3 k], Point[{k, 0}]}, {k, 1, 5}]]]  (* five growing points, drawn to a PDF file *)
In[1]:= Cases[ListPlot[{1, 4, 9}, PlotStyle -> Directive[Red, AbsolutePointSize[8]]], _AbsolutePointSize, Infinity]  (* as part of a plot style *)
```

### Notes

`AbsolutePointSize[d]` draws points with a diameter of `d` points (1/72 inch), whatever the size of the
plot. `PointSize[r]` gives the diameter as a fraction of the plot width instead.

The size is used in the plot window and in PDF files. The web figures on these pages draw every point
with one fixed marker size.
