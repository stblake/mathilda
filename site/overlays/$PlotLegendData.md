### Worked examples

```mathematica
In[1]:= Cases[Plot[Sin[x], {x, 0, Pi}, PlotLegends -> {"sine"}], _$PlotLegendData, Infinity]  (* Plot stores one entry, a colour and a label *)
In[1]:= Cases[Plot[{x, x^2}, {x, 0, 1}, PlotStyle -> {Red, Blue}, PlotLegends -> "Expressions"], _$PlotLegendData, Infinity]  (* one entry for each curve, in its own colour *)
In[1]:= Cases[ListPlot[{{1, 2}, {2, 3}}, DataRange -> All, PlotLegends -> {"a", "b"}], _$PlotLegendData, Infinity]  (* other plot functions use the same form *)
```

```mathematica
In[1]:= Cases[Show[Plot[Sin[x], {x, 0, 1}, PlotLegends -> {"s"}], Plot[Cos[x], {x, 0, 1}, PlotStyle -> Red, PlotLegends -> {"c"}]], _$PlotLegendData, Infinity]  (* Show joins the entries of its plots *)
In[1]:= Count[Plot[Sin[x], {x, 0, Pi}], _$PlotLegendData, Infinity]  (* without PlotLegends nothing is stored *)
In[1]:= MatchQ[$PlotLegendData[{RGBColor[1, 0, 0], "sin"}], _$PlotLegendData]  (* an inert head: it stays as written *)
```

### Notes

`$PlotLegendData[{colour, label}, ...]` holds the legend of a plot. It is internal: the plot functions add it to
the options of a `Graphics` object when `PlotLegends` is given, and the plot window and PDF export read it to draw the
legend box. You do not write it by hand, but you can read it, as above, to see which colour belongs to
which label.

It has the attributes `HoldAll` and `Protected` and no evaluation rule.
