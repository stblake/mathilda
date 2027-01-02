### Worked examples

```mathematica
In[1]:= GraphicsGrid[{{Plot[x, {x, -1, 1}], Plot[x^2, {x, -1, 1}]}, {Plot[x^3, {x, -1, 1}], Plot[x^4, {x, -1, 1}]}}]  (* two rows and two columns *)
In[1]:= GraphicsGrid[Table[ParametricPlot[{Sin[m t], Sin[n t + 1]}, {t, 0, 2 Pi}, PlotPoints -> 30, MaxRecursion -> 2], {m, 1, 3}, {n, 1, 3}]]  (* a table of Lissajous figures *)
In[1]:= GraphicsGrid[{{Plot[Sin[x], {x, 0, 6}], Plot[Cos[x], {x, 0, 6}]}, {Plot[Tanh[x], {x, -3, 3}]}}]  (* short rows are filled with empty places *)
In[1]:= GraphicsGrid[{{Null, Plot[x, {x, 0, 1}]}, {Plot[1 - x, {x, 0, 1}], Null}}]  (* Null leaves an empty place *)
```

```mathematica
In[1]:= GraphicsGrid[Partition[Table[Plot[ChebyshevT[n, x], {x, -1, 1}], {n, 1, 6}], 3], PlotLabel -> "Chebyshev polynomials"]  (* Partition arranges a list into rows *)
In[1]:= AbsoluteOptions[GraphicsGrid[{{Plot[x, {x, 0, 1}], Plot[x, {x, 0, 1}]}, {Plot[x, {x, 0, 1}], Plot[x, {x, 0, 1}]}}], PlotRange]  (* 2 cells and a gap of 0.1 in each direction *)
In[1]:= Head[GraphicsGrid[{{Plot[x, {x, 0, 1}]}}]]  (* the result is a single Graphics object *)
In[1]:= GraphicsGrid[{{Graphics3D[Line[{{0, 0, 0}, {1, 1, 1}}]]}}]  (* three-dimensional cells are not combined *)
```

### Options

`Options[GraphicsGrid]` is empty. Every option given to `GraphicsGrid` is passed to the resulting
[`Graphics`](Graphics.md), for example `PlotLabel`, `ImageSize` or `Background`. `Spacings` is accepted and
ignored: the gap is always 0.1 cell widths.

### Notes

`GraphicsGrid[{{g11, g12, ...}, {g21, ...}, ...}]` arranges two-dimensional graphics in rows and columns and
returns one `Graphics` object. All cells have the same width; a row is as high as its tallest picture. Axes
and frames are redrawn as plain lines, without tick labels.

For a single row or column use `GraphicsRow` or `GraphicsColumn`, which take a plain list.
