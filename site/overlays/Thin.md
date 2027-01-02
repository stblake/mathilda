### Worked examples

```mathematica
In[1]:= Thin  (* a name for a Thickness value *)
In[1]:= Graphics[{Thin, Table[Line[{{0, k}, {4, k}}], {k, 0, 4}], Table[Line[{{k, 0}, {k, 4}}], {k, 0, 4}]}]  (* a light grid *)
In[1]:= Plot[Evaluate[Table[Sin[k x], {k, 1, 4}]], {x, 0, Pi}, PlotStyle -> Thin]  (* fine lines keep a crowded plot readable *)
In[1]:= ContourPlot[x y, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 20, Contours -> 6, ContourStyle -> Directive[Gray, Thin]]  (* fine contour lines *)
```

### Notes

`Thin` evaluates to `Thickness[Tiny]`, a line 0.5 points wide. `Thick` is the opposite. For another width
use `Thickness[r]` or `AbsoluteThickness[d]`.
