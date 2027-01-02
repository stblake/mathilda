# Dotted

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Dotted`**

A graphics directive for dotted lines: Dashing\[{0, Small}\].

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
In[4]:= Dotted
Out[4]= Dashing[{0, Small}]
```

A dotted reference level

```mathematica
In[5]:= Plot[{Exp[-x], 0.37}, {x, 0, 3}, PlotStyle -> {Blue, Directive[Gray, Dotted]}]
Out[5]= -Graphics-
```

Round dots as wide as the line

```mathematica
In[6]:= Graphics[{Dotted, Thick, Circle[{0, 0}, 1]}]
Out[6]= -Graphics-
```

A dotted parametric curve

```mathematica
In[7]:= ParametricPlot[{Cos[t], Sin[2 t]}, {t, 0, 2 Pi}, PlotStyle -> Directive[Dotted, Red]]
Out[7]= -Graphics-
```

## Implementation notes

**What it is.** `Dotted` is a protected symbol whose own-value `Dashing[{0, Small}]` comes from
`register_directive` in `src/graphics/graphics_init.c`.

**Effect.** The zero length is what makes dots. `gfx_dash_pts` in `src/graphics/plot_common.c` keeps
the zero and turns `Small` into 4 points. The PDF writer (`set_stroke` in `graphics_export.c`) switches
to round line caps when a pattern contains a zero length, so each empty dash appears as a filled
circle of the line's width. The window renderer draws a dot for the same case in `dashed_segment`
(`render.c`).

- Inert, `Protected` heads; `Dashed`/`Dotted`/`DotDashed` are `Protected`
  OwnValues, as in the reference.

**Attributes:** `Protected`.

## References

**See also:** [Dashing](../../graphics/Dashing/), [AbsoluteDashing](../../graphics/AbsoluteDashing/), [Dashed](../../graphics/Dashed/), [DotDashed](../../graphics/DotDashed/), [Line](../../graphics/Line/), [Plot](../../graphics/Plot/), [ParametricPlot](../../graphics/ParametricPlot/), [Tiny](../../graphics/Tiny/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Dotted` evaluates to `Dashing[{0, Small}]`: dashes of length 0, which are drawn as dots, 4 points
apart. The size of a dot is the line thickness, so add `Thick` for larger dots.
