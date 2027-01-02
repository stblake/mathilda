### Worked examples

```mathematica
In[1]:= AbsoluteOptions[Plot[Sin[x], {x, 0, 2 Pi}], PlotRange]  (* the range the plot really uses *)
In[1]:= Options[Graphics[Circle[{1, 2}, 3]], PlotRange]  (* Options only reports what was written *)
In[1]:= AbsoluteOptions[Graphics[Circle[{1, 2}, 3]], PlotRange]  (* AbsoluteOptions computes the range from the shapes *)
```

```mathematica
In[1]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}]]  (* without a second argument: all stored options *)
In[1]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}], {PlotRange, Axes}]  (* a list of names *)
In[1]:= AbsoluteOptions[Plot[1/x, {x, -1, 1}], PlotRange]  (* at a pole the automatic range cuts the spikes *)
In[1]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}, PlotRange -> {Automatic, {0, 10}}], PlotRange]  (* Automatic is replaced, the given range is kept *)
In[1]:= AbsoluteOptions[Plot3D[x y, {x, 0, 1}, {y, 0, 2}], PlotRange]  (* three ranges for a surface *)
```

```mathematica
In[1]:= r = PlotRange /. AbsoluteOptions[Show[Plot[x, {x, 0, 1}], Plot[x^2, {x, 1, 2}]], PlotRange]  (* the range of combined plots, as a list *)
In[1]:= r[[2, 2]] - r[[2, 1]]  (* its height *)
In[1]:= AbsoluteOptions[Graphics[{}], PlotRange]  (* an empty drawing has no range *)
```

### Notes

`AbsoluteOptions[g]` gives the options stored in a graphic with `PlotRange` replaced by actual numbers.
`AbsoluteOptions[g, name]` and `AbsoluteOptions[g, {name1, ...}]` select options. Only `PlotRange` is
computed; other options are returned as `Options` gives them, and an option that is not stored in the
graphic is left out.

The range does not include the small margin that is added when the picture is drawn.
