### Worked examples

```mathematica
In[1]:= Cases[ContourPlot[x^2 + y^2, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 10, PlotLegends -> Automatic], _$StreamColorBar, Infinity]  (* the smallest and largest height, with the default colours *)
In[1]:= Cases[DensityPlot[x y, {x, 0, 1}, {y, 0, 2}, PlotPoints -> 5, PlotLegends -> Automatic, ColorFunction -> "Plasma"], _$StreamColorBar, Infinity]  (* the third part is the colour function *)
In[1]:= Cases[ComplexPlot[z, {z, -1 - I, 1 + I}, PlotPoints -> 5, PlotLegends -> Automatic], _$StreamColorBar, Infinity]  (* the phase from -Pi to Pi *)
In[1]:= Count[ContourPlot[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], _$StreamColorBar, Infinity]  (* without PlotLegends nothing is stored *)
In[1]:= Head[$StreamColorBar[-Pi, Pi, "Cyclic"]]  (* an inert head *)
```

### Notes

`$StreamColorBar[min, max, colours]` holds the data of the colour bar next to a plot: the values at its two ends
and the colour function. It is internal. `ContourPlot`, `DensityPlot` and `ComplexPlot` add it to the
options of the `Graphics` object when `PlotLegends -> Automatic` is given, and the plot window reads it to draw the
bar.

It has the attribute `Protected` and no evaluation rule. Reading it from a plot, as above, is an easy way to
find the range of heights that was sampled.
