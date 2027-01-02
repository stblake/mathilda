### Worked examples

```mathematica
In[1]:= Arrow[{{0, 0}, {1, 1}}]  (* an inert primitive pointing from the first to the last point *)
In[1]:= AbsoluteOptions[Graphics[Arrow[{{0, 0}, {3, 1}}]], PlotRange]  (* it takes part in the plot range like a Line *)
In[1]:= Export["/tmp/mathilda_Arrow1.pdf", Graphics[{Blue, Arrow[{{0, 0}, {1, 0}}], Red, Arrow[{{0, 0}, {1, 1}}]}]]  (* two vectors, drawn to a PDF file *)
In[1]:= Export["/tmp/mathilda_Arrow2.pdf", Graphics[{Disk[{0, 0}, 0.2], Disk[{2, 0}, 0.2], Arrow[{{0, 0}, {2, 0}}, 0.3]}]]  (* the second argument keeps both ends 0.3 away from the points *)
In[1]:= Export["/tmp/mathilda_Arrow3.pdf", Graphics[Arrow[BezierCurve[{{0, 0}, {1, 2}, {2, 0}}]], PlotRange -> {{0, 2}, {0, 1.2}}]]  (* an arrow along a curve, with the range given *)
In[1]:= Export["/tmp/mathilda_Arrow4.pdf", Plot[x^2, {x, 0, 2}, Epilog -> {Red, Arrow[{{0.5, 3}, {1, 1}}]}]]  (* pointing at a place on a plot *)
```

### Notes

`Arrow[{p1, ..., pn}]` is a `Line` with an arrow head at `pn`. `Arrow[pts, s]` leaves a gap of length `s`
at both ends, and `Arrow[pts, {s1, s2}]` sets the two gaps separately. These gaps, `BezierCurve` paths and
the `Arrowheads` directive for the size of the head are used in PDF output. Give a `PlotRange` with a
`BezierCurve`: its points do not set the range by themselves.

Arrows appear in the plot window and in PDF files. The web figures on these pages do not include them,
so the examples write PDF files.
