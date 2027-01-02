# Dashing

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Dashing[{r1, r2, ...}]`**

A style directive: draws subsequent lines dashed, alternating drawn and blank segments of lengths r1, r2, ... as fractions of the plot width (repeating cyclically).

**`Dashing[r]`**

Equal dashes and gaps of length r.

**`Dashing[{}]`**

Solid lines. The lengths may also be Tiny, Small, Medium or Large; Dashed, Dotted and DotDashed are shorthands.

## Examples (9)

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

### Applications (6)

The named patterns are Dashing values

```mathematica
In[4]:= {Dashed, Dotted, DotDashed}
Out[4]= {Dashing[{Small, Small}], Dashing[{0, Small}], Dashing[{0, Small, Small, Small}]}
```

Equal dashes and gaps, then long dashes with short gaps

```mathematica
In[5]:= Graphics[{Dashing[0.05], Line[{{0, 0}, {1, 0}}], Dashing[{0.1, 0.02}], Line[{{0, 1}, {1, 1}}]}]
Out[5]= -Graphics-
```

Lengths alternate between drawn and blank

```mathematica
In[6]:= Graphics[{Dashing[{0.1, 0.02, 0.02, 0.02}], Line[{{0, 0}, {1, 0}}]}]
Out[6]= -Graphics-
```

Named sizes; a zero length draws a dot

```mathematica
In[7]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {Dashing[{Large, Small}], Dashing[{0, Medium}]}]
Out[7]= -Graphics-
```

Combined with a colour

```mathematica
In[8]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> Directive[Red, Dashing[{0.03, 0.01}]]]
Out[8]= -Graphics-
```

An empty list returns to solid lines

```mathematica
In[9]:= Graphics[{Dashed, Line[{{0, 0}, {1, 0}}], Dashing[{}], Line[{{0, 1}, {1, 1}}]}]
Out[9]= -Graphics-
```

## Implementation notes

**What it is.** `Dashing` is an inert, protected directive registered by `register_inert` in
`src/graphics/graphics_init.c`. `Dashed`, `Dotted` and `DotDashed` evaluate to it.

**Who reads it.** `gfx_dash_pts` in `src/graphics/plot_common.c` converts the lengths to points. A
number is a fraction of the plot width; a size name comes from `gfx_named_size`. It doubles a list of
odd length, treats an empty or all-zero list as a solid line, keeps at most 64 lengths and rejects a
negative one. The window splits each line with `draw_polyline` (`render.c`), the PDF writer emits a
native dash array with round caps when a zero length is present (`set_stroke` in
`graphics_export.c`), and `graphics_json.c` writes the pattern for the notebook figure.

- Inert, `Protected` heads; `Dashed`/`Dotted`/`DotDashed` are `Protected`
  OwnValues, as in the reference.

**Attributes:** `Protected`.

## References

**See also:** [AbsoluteDashing](../../graphics/AbsoluteDashing/), [Dashed](../../graphics/Dashed/), [Dotted](../../graphics/Dotted/), [DotDashed](../../graphics/DotDashed/), [Line](../../graphics/Line/), [Plot](../../graphics/Plot/), [ParametricPlot](../../graphics/ParametricPlot/), [Tiny](../../graphics/Tiny/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)

## Notes & additional examples

### Notes

`Dashing[{r1, r2, ...}]` draws lines as a dash of length `r1`, a gap of `r2`, and so on, repeated along
the line. Lengths are fractions of the plot width. `Dashing[r]` means `Dashing[{r, r}]`.

- A length 0 draws a dot. `Dashing[{}]` and `Dashing[None]` give a solid line.
- A list of odd length is used twice, so dashes and gaps change places on the second pass.
- `Tiny`, `Small`, `Medium` and `Large` are 2, 4, 7 and 12 points.
- `AbsoluteDashing` gives the lengths in points.
