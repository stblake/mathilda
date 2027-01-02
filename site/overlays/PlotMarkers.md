### Worked examples

```mathematica
In[1]:= ListPlot[{1, 4, 9, 16}, PlotMarkers -> Automatic]  (* accepted; points are drawn as dots *)
In[1]:= ListPlot[{1, 4, 9}, PlotMarkers -> Automatic][[1]] === ListPlot[{1, 4, 9}][[1]]  (* the drawing is the same as without the option *)
In[1]:= Options[ListPlot, PlotMarkers]  (* the default value *)
In[1]:= ListPlot[{{1, 2, 3}, {3, 2, 1}}, PlotStyle -> {Red, Blue}]  (* use PlotStyle to tell data sets apart *)
```

### Notes

`PlotMarkers` is an option of `ListPlot` and `DiscretePlot` for choosing the symbol drawn at each data
point. It accepts `None` (default), `Automatic` and other values, but at present every point is drawn as
a round dot whatever the value. Use `PlotStyle` with colours or `PointSize` to tell data sets apart.
