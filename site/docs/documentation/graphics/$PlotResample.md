# $PlotResample

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$PlotResample[var, {f...}, {plotPoints, maxRecursion, maxPlotPoints, mesh, regionFunction, exclusions, colorFunction, colorFunctionScaling, filling, fillingStyle}]`**

Internal Plot metadata used by the renderer to re-sample curves at the current zoom. Not intended for direct use.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The last part of a plot: variable, functions and sampling options

```mathematica
In[1]:= Plot[Sin[x], {x, 0, 1}, PlotPoints -> 4, MaxRecursion -> 2][[-1]]
Out[1]= $PlotResample[x, {Sin[x]}, {4, 2, -1, {None, None}, None, Automatic, None, 1, None, None}]
```

One record for all curves of the plot

```mathematica
In[2]:= Cases[Plot[{x, x^2}, {x, 0, 1}], $PlotResample[v_, f_, _] :> Length[f], Infinity]
Out[2]= {2}
```

Show removes it: the record describes one plot only

```mathematica
In[3]:= Count[Show[Plot[x, {x, 0, 1}], Plot[x^2, {x, 0, 1}]], _$PlotResample, Infinity]
Out[3]= 0
```

Data plots have nothing to sample again

```mathematica
In[4]:= Count[ListPlot[{1, 2, 3}], _$PlotResample, Infinity]
Out[4]= 0
```

HoldAll keeps the plotted functions unevaluated

```mathematica
In[5]:= Attributes[$PlotResample]
Out[5]= {HoldAll, Protected}
```

No meaning on its own: it stays as written

```mathematica
In[6]:= $PlotResample[x, {Sin[x]}, {}]
Out[6]= $PlotResample[x, {Sin[x]}, {}]
```

## Implementation notes

**Definition.** `$PlotResample` is an **internal metadata head** that `Plot` embeds inside
the `Graphics` object it returns, so the renderer can re-sample the curves when the view is
zoomed. It is not a user function: `graphics_init` (`src/graphics/graphics_init.c`) stamps
it `HoldAll | Protected` and sets a docstring that says outright it is not intended for
direct use; the node is built in
`src/graphics/plot.c` and read there by `plot_resample`, which the window loop in
`src/graphics/render.c` calls after a zoom.

**Representation.** `$PlotResample` is a bare `EXPR_SYMBOL` (`Head[$PlotResample]` is
`Symbol`, `Attributes[$PlotResample]` is `{HoldAll, Protected}`). In use it heads a
three-argument form `$PlotResample[var, {bodies}, {opts...}]`, where `bodies` are the
unevaluated plotted expressions and `opts` is the packed option vector (`plotPoints`,
`maxRecursion`, `maxPlotPoints`, mesh, region function, exclusions, colour function and its
scaling, filling, filling style). `HoldAll` is what keeps the bodies and the held option
values unevaluated through the surrounding `Graphics` re-evaluation.

**Usage & limits.** It exists only as a carrier: after a zoom, `plot_resample` samples the
stored bodies over the new coordinate window instead of rescaling a fixed polyline. `Show`
(`src/graphics/show.c`) drops the node when it combines graphics. It has no standalone value — written by hand it simply stays
unevaluated — and is an implementation detail of `Plot`'s zoomable output.

**Attributes:** `HoldAll`, `Protected`.

## References

- Source: [`src/graphics/plot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`$PlotResample[var, {f1, ...}, {opts ...}]` is an internal record that `Plot` stores in its result. When you zoom in the
plot window, the functions are sampled again over the visible part, so the curve stays smooth. You do not
write it by hand.

Its third part lists, in order, the values for `PlotPoints`, `MaxRecursion`, `MaxPlotPoints` (-1 for no limit), the
mesh, `RegionFunction`, `Exclusions`, `ColorFunction`, `ColorFunctionScaling`, `Filling` and `FillingStyle`.
