# PlotMarkers

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`PlotMarkers`**

A ListPlot option naming the markers used for points (default None). Currently accepted but rendered with the default marker.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

Accepted; points are drawn as dots

```mathematica
In[1]:= ListPlot[{1, 4, 9, 16}, PlotMarkers -> Automatic]
Out[1]= -Graphics-
```

The drawing is the same as without the option

```mathematica
In[2]:= ListPlot[{1, 4, 9}, PlotMarkers -> Automatic][[1]] === ListPlot[{1, 4, 9}][[1]]
Out[2]= True
```

The default value

```mathematica
In[3]:= Options[ListPlot, PlotMarkers]
Out[3]= {PlotMarkers -> None}
```

Use PlotStyle to tell data sets apart

```mathematica
In[4]:= ListPlot[{{1, 2, 3}, {3, 2, 1}}, PlotStyle -> {Red, Blue}]
Out[4]= -Graphics-
```

## Implementation notes

**What it is.** `PlotMarkers` is an inert, protected option name registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `split_options` in `src/graphics/listplot.c` recognises the option for `ListPlot` and
`DiscretePlot` and records only whether it was given with a value other than `None`. No drawing code uses
that flag: `emit_dataset` always writes one `Point` primitive for the data set, which the renderers draw as
disks. The option is accepted so that input which contains it still produces a plot.

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/listplot.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/listplot.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`PlotMarkers` is an option of `ListPlot` and `DiscretePlot` for choosing the symbol drawn at each data
point. It accepts `None` (default), `Automatic` and other values, but at present every point is drawn as
a round dot whatever the value. Use `PlotStyle` with colours or `PointSize` to tell data sets apart.
