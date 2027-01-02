### Worked examples

```mathematica
In[1]:= Plot[Sin[x], {x, 0, 1}, PlotPoints -> 4, MaxRecursion -> 2][[-1]]  (* the last part of a plot: variable, functions and sampling options *)
In[1]:= Cases[Plot[{x, x^2}, {x, 0, 1}], $PlotResample[v_, f_, _] :> Length[f], Infinity]  (* one record for all curves of the plot *)
In[1]:= Count[Show[Plot[x, {x, 0, 1}], Plot[x^2, {x, 0, 1}]], _$PlotResample, Infinity]  (* Show removes it: the record describes one plot only *)
In[1]:= Count[ListPlot[{1, 2, 3}], _$PlotResample, Infinity]  (* data plots have nothing to sample again *)
In[1]:= Attributes[$PlotResample]  (* HoldAll keeps the plotted functions unevaluated *)
In[1]:= $PlotResample[x, {Sin[x]}, {}]  (* no meaning on its own: it stays as written *)
```

### Notes

`$PlotResample[var, {f1, ...}, {opts ...}]` is an internal record that `Plot` stores in its result. When you zoom in the
plot window, the functions are sampled again over the visible part, so the curve stays smooth. You do not
write it by hand.

Its third part lists, in order, the values for `PlotPoints`, `MaxRecursion`, `MaxPlotPoints` (-1 for no limit), the
mesh, `RegionFunction`, `Exclusions`, `ColorFunction`, `ColorFunctionScaling`, `Filling` and `FillingStyle`.
