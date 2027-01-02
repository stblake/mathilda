# Dashed

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Dashed`**

A graphics directive for dashed lines: Dashing\[{Small, Small}\].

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
In[4]:= Dashed
Out[4]= Dashing[{Small, Small}]
```

Same colour, told apart by the pattern

```mathematica
In[5]:= Plot[{Sin[x], Sin[x]^2}, {x, 0, 2 Pi}, PlotStyle -> {Blue, Directive[Blue, Dashed]}]
Out[5]= -Graphics-
```

Construction lines in a diagram

```mathematica
In[6]:= Graphics[{Circle[{0, 0}, 1], Dashed, Line[{{-1, 0}, {1, 0}}], Line[{{0, -1}, {0, 1}}]}]
Out[6]= -Graphics-
```

A dashed implicit curve

```mathematica
In[7]:= ContourPlot[x^2 + y^2 == 1, {x, -1.5, 1.5}, {y, -1.5, 1.5}, PlotPoints -> 20, ContourStyle -> Dashed]
Out[7]= -Graphics-
```

## Implementation notes

**What it is.** `Dashed` is a protected symbol with the own-value `Dashing[{Small, Small}]`, set by
`register_directive` in `src/graphics/graphics_init.c`. The name is replaced as soon as the graphic is
evaluated.

**Effect.** `gfx_dash_pts` in `src/graphics/plot_common.c` converts each `Small` through
`gfx_named_size` to 4 points, so the pattern is the same at every plot size. The window, PDF and
notebook renderers use that result. As a directive it lasts to the end of its list; `Dashing[{}]`
switches back to solid lines inside the same list.

- Inert, `Protected` heads; `Dashed`/`Dotted`/`DotDashed` are `Protected`
  OwnValues, as in the reference.

**Attributes:** `Protected`.

## References

**See also:** [Dashing](../../graphics/Dashing/), [AbsoluteDashing](../../graphics/AbsoluteDashing/), [Dotted](../../graphics/Dotted/), [DotDashed](../../graphics/DotDashed/), [Line](../../graphics/Line/), [Plot](../../graphics/Plot/), [ParametricPlot](../../graphics/ParametricPlot/), [Tiny](../../graphics/Tiny/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Dashed` evaluates to `Dashing[{Small, Small}]`: dashes of 4 points with gaps of 4 points. `Dotted` and
`DotDashed` are the other named patterns, and `Dashing` or `AbsoluteDashing` gives any other.
