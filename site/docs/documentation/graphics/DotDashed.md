# DotDashed

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DotDashed`**

A graphics directive for dot-dashed lines: Dashing\[{0, Small, Small, Small}\].

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Dashed
Out[1]= Dashing[{Small, Small}]

In[2]:= Dotted
Out[2]= Dashing[{0, Small}]

In[3]:= Graphics[{Dashed, Line[{{0, 0}, {1, 1}}]}]
Out[3]= -Graphics-
```

### Applications (4)

A name for a Dashing value

```mathematica
In[4]:= DotDashed
Out[4]= Dashing[{0, Small, Small, Small}]
```

The three named patterns together

```mathematica
In[5]:= Plot[{Sin[x], Cos[x], Sin[x] Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {Dashed, Dotted, DotDashed}]
Out[5]= -Graphics-
```

The centre line of a drawing

```mathematica
In[6]:= Graphics[{Rectangle[{0, 0}, {4, 2}], Red, DotDashed, Line[{{-0.5, 1}, {4.5, 1}}]}]
Out[6]= -Graphics-
```

With a colour and a width

```mathematica
In[7]:= Plot[Tanh[x], {x, -3, 3}, PlotStyle -> Directive[DotDashed, Thick, Brown]]
Out[7]= -Graphics-
```

## Implementation notes

**What it is.** `DotDashed` is a protected symbol with the own-value
`Dashing[{0, Small, Small, Small}]`, set by `register_directive` in `src/graphics/graphics_init.c`.

**Effect.** The four lengths alternate between drawn and blank: a zero-length dash that shows as a dot,
a gap, a dash, a gap. `gfx_dash_pts` in `src/graphics/plot_common.c` converts every `Small` to 4
points, so one period is 12 points long at any plot size. The window (`draw_polyline` in `render.c`),
the PDF writer (`set_stroke` in `graphics_export.c`) and the notebook writer (`graphics_json.c`) all
draw from that list.

- Inert, `Protected` heads; `Dashed`/`Dotted`/`DotDashed` are `Protected`
  OwnValues, as in the reference.

**Attributes:** `Protected`.

## References

**See also:** [Dashing](../../graphics/Dashing/), [AbsoluteDashing](../../graphics/AbsoluteDashing/), [Dashed](../../graphics/Dashed/), [Dotted](../../graphics/Dotted/), [Line](../../graphics/Line/), [Plot](../../graphics/Plot/), [ParametricPlot](../../graphics/ParametricPlot/), [Tiny](../../graphics/Tiny/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`DotDashed` evaluates to `Dashing[{0, Small, Small, Small}]`: a dot, a gap, a dash and a gap, with 4
points for each of the last three. It is the usual style for centre lines and for a third curve next to
`Dashed` and `Dotted` ones.
