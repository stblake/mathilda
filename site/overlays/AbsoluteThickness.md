### Worked examples

```mathematica
In[1]:= Graphics[Table[{AbsoluteThickness[k], Line[{{0, k}, {1, k}}]}, {k, 1, 8}]]  (* lines 1 to 8 points wide *)
In[1]:= Plot[Cos[x], {x, 0, 2 Pi}, PlotStyle -> AbsoluteThickness[5]]  (* a 5 point curve, whatever the size of the plot *)
In[1]:= Plot[{x, x^2}, {x, 0, 1}, PlotStyle -> {Directive[Blue, AbsoluteThickness[1]], Directive[Red, AbsoluteThickness[4]]}]  (* a thin and a heavy curve *)
```

```mathematica
In[1]:= Cases[RegionPlot[x < y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], _AbsoluteThickness, Infinity]  (* RegionPlot outlines its region with 2 point lines *)
In[1]:= AbsoluteThickness[Large]  (* a named size is allowed: 3 points, as in Thickness[Large] *)
```

### Notes

`AbsoluteThickness[d]` sets the line width to `d` points (1/72 inch), independent of the size of the
plot. Use `Thickness[r]` for a width that scales with the plot. The size names `Tiny`, `Small`,
`Medium` and `Large` mean 0.5, 1, 2 and 3 points in both.
