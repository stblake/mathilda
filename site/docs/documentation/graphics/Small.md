# Small

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Small`**

A small named size, as in Dashing\[{Small, Small}\] or PointSize\[Small\].

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Thickness[Large]
Out[1]= Thickness[Large]
```

### Applications (4)

Small is the length behind Dashed

```mathematica
In[2]:= Dashed
Out[2]= Dashing[{Small, Small}]
```

The four named widths, Small is the second

```mathematica
In[3]:= Graphics[Table[{Thickness[{Tiny, Small, Medium, Large}[[k]]], Line[{{0, -k}, {1, -k}}]}, {k, 4}]]
Out[3]= -Graphics-
```

Long dashes with small gaps

```mathematica
In[4]:= Plot[Cos[x], {x, 0, 2 Pi}, PlotStyle -> Directive[Red, Dashing[{Large, Small}]]]
Out[4]= -Graphics-
```

A picture 180 pixels wide

```mathematica
In[5]:= Plot[x^2, {x, -1, 1}, ImageSize -> Small]
Out[5]= -Graphics-
```

## Implementation notes

**What it is.** `Small` is an inert, protected symbol registered in `src/graphics/graphics_init.c`. The
named patterns `Dashed`, `Dotted` and `DotDashed` are written in terms of it.

**Who reads it.** `gfx_named_size` in `src/graphics/plot_common.c` maps it to 1 point for a thickness, 3
points for a point diameter and 4 points for a dash or gap. The callers are `gfx_thickness_pts`,
`gfx_point_radius_pts` and `gfx_dash_pts`, shared by the window, PDF and notebook renderers. In
`ImageSize -> Small`, `parse_image_size` in `graphics_json.c` reads it as 180 pixels.

**Attributes:** `Protected`.

## References

**See also:** [Tiny](../../graphics/Tiny/), [Medium](../../graphics/Medium/), [Large](../../graphics/Large/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Small` is a size name between `Tiny` and `Medium`. What it measures depends on where it is used:

| used in | size |
|---|---|
| `Thickness`, `AbsoluteThickness` | 1 point |
| `PointSize`, `AbsolutePointSize` | diameter 3 points |
| `Dashing`, `AbsoluteDashing` | 4 points |
| `ImageSize` | 180 pixels (notebook and web figures) |
