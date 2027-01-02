# Directive

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Directive[g1, g2, ...]`**

A single graphics directive combining the directives gi, e.g. PlotStyle -\> Directive\[Red, Dashed, Thick\].

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Directive[Red, Dashed]
Out[1]= Directive[RGBColor[1, 0, 0], Dashing[{Small, Small}]]
```

### Applications (6)

Groups styles into one item; named styles are expanded

```mathematica
In[2]:= Directive[Red, Thick]
Out[2]= Directive[RGBColor[1, 0, 0], Thickness[Large]]
```

Several styles for each curve

```mathematica
In[3]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {Directive[Red, Thick], Directive[Blue, Dashed]}]
Out[3]= -Graphics-
```

Without Directive a list is one style per curve: here only Red is used

```mathematica
In[4]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> {Red, Dashed}]
Out[4]= -Graphics-
```

Applies to every primitive after it

```mathematica
In[5]:= Graphics[{Directive[Purple, AbsoluteThickness[4]], Circle[{0, 0}, 1], Line[{{-1, 0}, {1, 0}}]}]
Out[5]= -Graphics-
```

The effect ends with the enclosing list

```mathematica
In[6]:= Graphics[{{Directive[Red, Thick], Line[{{0, 0}, {1, 1}}]}, Line[{{0, 1}, {1, 0}}]}]
Out[6]= -Graphics-
```

As a contour style

```mathematica
In[7]:= ContourPlot[x^2 - y^2, {x, -1, 1}, {y, -1, 1}, Contours -> 5, PlotPoints -> 20, ContourStyle -> Directive[Darker[Green], Dashed]]
Out[7]= -Graphics-
```

## Implementation notes

**What it is.** `Directive` is an inert, protected head registered by `register_inert` in
`src/graphics/graphics_init.c`. Its arguments evaluate normally, so `Red` inside it becomes
`RGBColor[1, 0, 0]`, and the wrapper stays.

**Who reads it.** In `src/graphics/render.c`, `draw_primitive` applies each argument in the current
style scope, unlike a `List`, which opens a new scope and restores the old style at its end.
`apply_directive` in `graphics_export.c` does the same for PDF output and `apply_style_2d` in
`graphics_json.c` for the notebook figure. The plot functions resolve `PlotStyle` entries with
`plot_curve_style` and `plot_series_style` in `plot_common.c`, which take a `Directive` as one
entry and cycle through the members of a list.

- Inert, `Protected` head; its arguments evaluate (so `Red` becomes
  `RGBColor[1, 0, 0]`).

**Attributes:** `Protected`.

## References

**See also:** [Plot](../../graphics/Plot/), [ParametricPlot](../../graphics/ParametricPlot/), [ListPlot](../../graphics/ListPlot/), [Protected](../../expression-information/Protected/), [Red](../../graphics/Red/)

- Source: [`src/graphics/render.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/render.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Notes

`Directive[g1, g2, ...]` combines colours, opacity, thickness, dashing and point sizes into a single
style. Its main use is in `PlotStyle`, `ContourStyle`, `MeshStyle` and similar options, where a
list means "one style for each curve", so a style with two parts needs `Directive`.

Later parts win when two parts set the same property.
