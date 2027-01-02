# AbsoluteDashing

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AbsoluteDashing[{d1, d2, ...}]`**

A style directive: like Dashing but with segment lengths in printer's points.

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

10 point dashes with 5 point gaps

```mathematica
In[4]:= Graphics[{AbsoluteDashing[{10, 5}], Line[{{0, 0}, {1, 0}}]}]
Out[4]= -Graphics-
```

Dashes of growing length

```mathematica
In[5]:= Graphics[Table[{AbsoluteDashing[{2 k, 4}], Line[{{0, k}, {1, k}}]}, {k, 1, 6}]]
Out[5]= -Graphics-
```

Dash-dot and dotted curves

```mathematica
In[6]:= Plot[{Sin[x], Sin[2 x]}, {x, 0, 2 Pi}, PlotStyle -> {AbsoluteDashing[{12, 4, 2, 4}], AbsoluteDashing[{0, 6}]}]
Out[6]= -Graphics-
```

A single number is used for dash and gap

```mathematica
In[7]:= Plot[Cos[x], {x, 0, 2 Pi}, PlotStyle -> Directive[Purple, Thick, AbsoluteDashing[8]]]
Out[7]= -Graphics-
```

## Implementation notes

**What it is.** `AbsoluteDashing` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** `gfx_dash_pts` in `src/graphics/plot_common.c` accepts both dashing heads. For this
one the lengths are used directly as points, where `Dashing` multiplies them by the plot width. The
other rules are shared: a single number stands for an equal dash and gap, a list of odd length is
doubled, an empty or all-zero list means solid, and no more than 64 lengths are kept. The window
(`render.c`), PDF (`graphics_export.c`) and notebook (`graphics_json.c`) renderers all call it.

- Inert, `Protected` heads; `Dashed`/`Dotted`/`DotDashed` are `Protected`
  OwnValues, as in the reference.

**Attributes:** `Protected`.

## References

**See also:** [Dashing](../../graphics/Dashing/), [Dashed](../../graphics/Dashed/), [Dotted](../../graphics/Dotted/), [DotDashed](../../graphics/DotDashed/), [Line](../../graphics/Line/), [Plot](../../graphics/Plot/), [ParametricPlot](../../graphics/ParametricPlot/), [Tiny](../../graphics/Tiny/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)

## Notes & additional examples

### Notes

`AbsoluteDashing[{d1, d2, ...}]` is `Dashing` with the lengths given in points (1/72 inch), so the
pattern does not change with the size of the plot. `AbsoluteDashing[d]` means `{d, d}`, a length 0
draws a dot, and an empty list gives a solid line.
