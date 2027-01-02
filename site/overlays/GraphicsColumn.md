### Worked examples

```mathematica
In[1]:= GraphicsColumn[{Plot[Sin[x], {x, 0, 10}], Plot[Cos[x], {x, 0, 10}]}]  (* one plot above the other *)
In[1]:= GraphicsColumn[Table[Plot[BesselJ[n, x], {x, 0, 20}], {n, 0, 2}]]  (* curves with a common x range line up *)
In[1]:= GraphicsColumn[{Plot[Exp[-x] Sin[6 x], {x, 0, 4}, Frame -> True], Plot[Exp[-x], {x, 0, 4}, Frame -> True]}, PlotLabel -> "signal and envelope"]  (* with frames and a title *)
In[1]:= GraphicsColumn[{Plot[x, {x, 0, 1}], "", Plot[x^2, {x, 0, 1}]}]  (* an empty string leaves a gap *)
```

```mathematica
In[1]:= AbsoluteOptions[GraphicsColumn[{Plot[x, {x, 0, 1}], Plot[x^2, {x, 0, 1}]}], PlotRange]  (* two heights of 0.618 and a gap of 0.1 *)
In[1]:= GraphicsColumn[{GraphicsRow[{Plot[x, {x, 0, 1}], Plot[x^2, {x, 0, 1}]}], Plot[x^3, {x, 0, 1}]}]  (* a row inside a column *)
In[1]:= GraphicsColumn[{a, b}]  (* symbols are not graphics: stays unevaluated *)
In[1]:= Head[GraphicsColumn[{Plot[x, {x, 0, 1}]}]]  (* the result is a single Graphics object *)
```

### Options

`Options[GraphicsColumn]` is empty. Every option given to `GraphicsColumn` is passed to the resulting
[`Graphics`](Graphics.md), for example `PlotLabel`, `ImageSize` or `Background`. `Spacings` is accepted and
ignored: the gap is always 0.1 cell widths.

### Notes

`GraphicsColumn[{g1, g2, ...}]` combines two-dimensional graphics into one picture, top to bottom. All
pictures get the same width and keep their own aspect ratio, so plots with the same x range can be
compared vertically. Axes and frames are redrawn as plain lines, without tick labels.

The result is a `Graphics` object, so it can be a cell of another layout.
