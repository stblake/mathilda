# $StreamColorBar

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$StreamColorBar[speed_min, speed_max]`**

Internal StreamPlot metadata. Instructs the renderer to draw a vertical speed color scale bar (dark blue = slow, yellow = fast). Not intended for direct use.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The smallest and largest height, with the default colours

```mathematica
In[1]:= Cases[ContourPlot[x^2 + y^2, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 10, PlotLegends -> Automatic], _$StreamColorBar, Infinity]
Out[1]= {$StreamColorBar[0.0, 2.0, Automatic]}
```

The third part is the colour function

```mathematica
In[2]:= Cases[DensityPlot[x y, {x, 0, 1}, {y, 0, 2}, PlotPoints -> 5, PlotLegends -> Automatic, ColorFunction -> "Plasma"], _$StreamColorBar, Infinity]
Out[2]= {$StreamColorBar[0.0, 2.0, "Plasma"]}
```

The phase from -Pi to Pi

```mathematica
In[3]:= Cases[ComplexPlot[z, {z, -1 - I, 1 + I}, PlotPoints -> 5, PlotLegends -> Automatic], _$StreamColorBar, Infinity]
Out[3]= {$StreamColorBar[-3.14159, 3.14159, "Cyclic"]}
```

Without PlotLegends nothing is stored

```mathematica
In[4]:= Count[ContourPlot[x y, {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5], _$StreamColorBar, Infinity]
Out[4]= 0
```

An inert head

```mathematica
In[5]:= Head[$StreamColorBar[-Pi, Pi, "Cyclic"]]
Out[5]= $StreamColorBar
```

## Implementation notes

**Definition.** `$StreamColorBar` is an **internal metadata head** — not a user-facing
function. It records the data needed to draw a colour-scale bar beside a plot:
`$StreamColorBar[min, max]` for a density/contour scale, or
`$StreamColorBar[min, max, colourFnOrName]` for a complex-plot phase wheel. It is
emitted by the plot builders and read back by the renderer.

**Representation.** A bare `EXPR_SYMBOL` head (interned `SYM_StreamColorBar`,
`Protected`). `contourplot.c` appends `$StreamColorBar[zmin, zmax, ...]` to the
`Graphics[...]` option list when `PlotLegends -> Automatic`; `complexplot.c` appends
`$StreamColorBar[-Pi, Pi, cfn_or_"Cyclic"]` for its phase bar; `render.c`'s
`find_color_bar` locates the node in the option list and draws the bar.

**Usage & limits.** Internal plumbing: a user never writes `$StreamColorBar` directly,
and it is meaningful only as an item in a graphics option list. Evaluated on its own it
stays symbolic (no evaluation rule). It is documented here only because it is reachable
from the symbol table (`Names["*"]`).

*Internal symbol — shown below only structurally; it has no standalone mathematical
example.*

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_plot_range_complex.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot_range_complex.c)

## Notes & additional examples

### Notes

`$StreamColorBar[min, max, colours]` holds the data of the colour bar next to a plot: the values at its two ends
and the colour function. It is internal. `ContourPlot`, `DensityPlot` and `ComplexPlot` add it to the
options of the `Graphics` object when `PlotLegends -> Automatic` is given, and the plot window reads it to draw the
bar.

It has the attribute `Protected` and no evaluation rule. Reading it from a plot, as above, is an easy way to
find the range of heights that was sampled.
