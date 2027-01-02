# $PlotLegendData

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$PlotLegendData[{color1, label1}, ...]`**

Internal Plot metadata read by the renderer to draw a legend box. Not intended for direct use.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Plot stores one entry, a colour and a label

```mathematica
In[1]:= Cases[Plot[Sin[x], {x, 0, Pi}, PlotLegends -> {"sine"}], _$PlotLegendData, Infinity]
Out[1]= {$PlotLegendData[{RGBColor[0.2, 0.4, 0.8], "sine"}]}
```

One entry for each curve, in its own colour

```mathematica
In[2]:= Cases[Plot[{x, x^2}, {x, 0, 1}, PlotStyle -> {Red, Blue}, PlotLegends -> "Expressions"], _$PlotLegendData, Infinity]
Out[2]= {$PlotLegendData[{RGBColor[1, 0, 0], "x"}, {RGBColor[0, 0, 1], "x^2"}]}
```

Other plot functions use the same form

```mathematica
In[3]:= Cases[ListPlot[{{1, 2}, {2, 3}}, DataRange -> All, PlotLegends -> {"a", "b"}], _$PlotLegendData, Infinity]
Out[3]= {$PlotLegendData[{RGBColor[0.368417, 0.506779, 0.709798], "a"}, {RGBColor[0.880722, 0.611041, 0.142051], "b"}]}
```

Show joins the entries of its plots

```mathematica
In[4]:= Cases[Show[Plot[Sin[x], {x, 0, 1}, PlotLegends -> {"s"}], Plot[Cos[x], {x, 0, 1}, PlotStyle -> Red, PlotLegends -> {"c"}]], _$PlotLegendData, Infinity]
Out[4]= {$PlotLegendData[{RGBColor[0.2, 0.4, 0.8], "s"}, {RGBColor[1, 0, 0], "c"}]}
```

Without PlotLegends nothing is stored

```mathematica
In[5]:= Count[Plot[Sin[x], {x, 0, Pi}], _$PlotLegendData, Infinity]
Out[5]= 0
```

An inert head: it stays as written

```mathematica
In[6]:= MatchQ[$PlotLegendData[{RGBColor[1, 0, 0], "sin"}], _$PlotLegendData]
Out[6]= True
```

## Implementation notes

**Definition.** `$PlotLegendData` is an **internal metadata head** — not a user-facing
function. It carries the legend of a plot inside the option list of a `Graphics[...]`
object: `$PlotLegendData[{colour, label}, {colour, label}, ...]`, one entry per curve.
It is built by `Plot` (and friends) when `PlotLegends` is given, and read back by the
renderer when it draws the legend box.

**Representation.** A bare `EXPR_SYMBOL` head (interned `SYM_PlotLegendData`) with the
attributes `{HoldAll, Protected}`. `build_legend_meta` and its variants in `plot_common.c` construct it from the
`PlotLegends` option; the plot function appends it to the `Graphics[...]` option sequence;
`render.c`'s `find_legend_data` locates it there, and `Show[]` concatenates the
`$PlotLegendData` entries of several graphics into one combined legend (while dropping
`$PlotResample`). `HoldAll` keeps the stored `{colour, label}` pairs from re-evaluating.

**Usage & limits.** Internal plumbing: a user never writes `$PlotLegendData` directly,
and it is meaningful only as an item in a graphics option list. Evaluated on its own it
stays symbolic (it has no evaluation rule). It is documented here for completeness
because it is reachable from the symbol table (`Names["*"]`).

*Internal symbol — shown below only structurally; it has no standalone mathematical
example.*

**Attributes:** `HoldAll`, `Protected`.

## References

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_parametricplot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parametricplot.c)
- Tests: [`tests/test_plot3d_styles.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot3d_styles.c)

## Notes & additional examples

### Notes

`$PlotLegendData[{colour, label}, ...]` holds the legend of a plot. It is internal: the plot functions add it to
the options of a `Graphics` object when `PlotLegends` is given, and the plot window and PDF export read it to draw the
legend box. You do not write it by hand, but you can read it, as above, to see which colour belongs to
which label.

It has the attributes `HoldAll` and `Protected` and no evaluation rule.
