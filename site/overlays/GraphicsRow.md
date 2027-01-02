### Worked examples

```mathematica
In[1]:= GraphicsRow[{Plot[Sin[x], {x, 0, 6}], Plot[Cos[x], {x, 0, 6}]}]  (* two plots side by side *)
In[1]:= GraphicsRow[Table[Plot[Sin[x]^k, {x, 0, 6}], {k, 1, 3}], PlotLabel -> "powers of the sine"]  (* options apply to the whole picture *)
In[1]:= GraphicsRow[Table[ParametricPlot[{Cos[t], Sin[k t]}, {t, 0, 2 Pi}], {k, 1, 4}]]  (* a family of curves as small multiples *)
In[1]:= GraphicsRow[{Plot[x, {x, 0, 1}], Null, Plot[x^2, {x, 0, 1}]}]  (* Null leaves an empty place *)
```

```mathematica
In[1]:= Head[GraphicsRow[{Plot[x, {x, 0, 1}]}]]  (* the result is a single Graphics object *)
In[1]:= AbsoluteOptions[GraphicsRow[{Plot[x, {x, 0, 1}], Plot[x^2, {x, 0, 1}]}], PlotRange]  (* each cell is 1 wide, with a gap of 0.1 *)
In[1]:= InputForm[GraphicsRow[{Graphics[Line[{{0, 0}, {5, 5}}]]}]]  (* coordinates are scaled into the cell *)
In[1]:= GraphicsRow[{}]  (* nothing to draw: stays unevaluated *)
```

### Options

`Options[GraphicsRow]` is empty. Every option given to `GraphicsRow` is passed to the resulting
[`Graphics`](Graphics.md), for example `PlotLabel`, `ImageSize` or `Background`. `Spacings` is accepted and
ignored: the gap is always 0.1 cell widths.

### Notes

`GraphicsRow[{g1, g2, ...}]` combines two-dimensional graphics into one picture, left to right. Each picture is
scaled to the same width and keeps its aspect ratio. Axes and frames are redrawn as plain lines, without
tick labels. The elements must be `Graphics` objects, or `Null`, `None` or `""` for an empty place;
with a `Graphics3D` element the call stays unevaluated.

`GraphicsColumn` stacks pictures and `GraphicsGrid` arranges them in rows and columns. `Show` draws several
graphics in the same coordinates instead.
