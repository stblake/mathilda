### Worked examples

```mathematica
In[1]:= {Thick, Thin}  (* the two named line widths are Thickness values *)
In[1]:= Graphics[{Thickness[0.02], Line[{{0, 0}, {1, 1}}], Thickness[0.005], Line[{{0, 1}, {1, 0}}]}]  (* widths as a fraction of the plot width *)
In[1]:= Graphics[Table[{Thickness[0.004 k], Circle[{0, 0}, k]}, {k, 1, 5}]]  (* circles with growing line width *)
```

```mathematica
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> Thickness[0.01]]  (* a wide curve *)
In[1]:= Plot[{Sin[x], Sin[x]^3}, {x, 0, 2 Pi}, PlotStyle -> {Thickness[Large], Thickness[Tiny]}]  (* named widths for two curves *)
In[1]:= Cases[Plot[x, {x, 0, 1}, PlotStyle -> Directive[Red, Thickness[0.01]]], _Thickness, Infinity]  (* the style is stored in the graphic *)
```

### Notes

`Thickness[r]` draws lines with a width of `r` times the width of the plot, so the line scales with the
picture. `Thickness[Tiny]`, `Small`, `Medium` and `Large` are fixed widths of 0.5, 1, 2 and 3 points.
`AbsoluteThickness[d]` gives the width directly in points.

It is a directive: inside a list it applies to the lines, circles and arrows after it.
