# Tiny

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Tiny`**

The smallest named size, as in Thickness\[Tiny\] or PointSize\[Tiny\].

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Thickness[Large]
Out[1]= Thickness[Large]
```

### Applications (4)

Tiny is the width behind Thin

```mathematica
In[2]:= Thin
Out[2]= Thickness[Tiny]
```

The thinnest and the widest named line

```mathematica
In[3]:= Graphics[{Thickness[Tiny], Line[{{0, 0}, {1, 1}}], Thickness[Large], Line[{{0, 1}, {1, 0}}]}]
Out[3]= -Graphics-
```

Very short dashes

```mathematica
In[4]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> Dashing[{Tiny, Tiny}]]
Out[4]= -Graphics-
```

A picture 90 pixels wide

```mathematica
In[5]:= Plot[Sin[x], {x, 0, 2 Pi}, ImageSize -> Tiny]
Out[5]= -Graphics-
```

## Implementation notes

**What it is.** `Tiny` is an inert, protected symbol registered in `src/graphics/graphics_init.c`. It
has no value; a directive that contains it is interpreted when the picture is drawn.

**Who reads it.** `gfx_named_size` in `src/graphics/plot_common.c` holds one small table per use: 0.5
points for a thickness, 2 points for a point diameter and 2 points for a dash. It is called by
`gfx_thickness_pts`, `gfx_point_radius_pts` and `gfx_dash_pts`, which serve the window, PDF and
notebook renderers. As an `ImageSize` it is read by `parse_image_size` in `graphics_json.c`, where it
means 90 pixels.

**Attributes:** `Protected`.

## References

**See also:** [Small](../../graphics/Small/), [Medium](../../graphics/Medium/), [Large](../../graphics/Large/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Tiny` is the smallest of the four size names `Tiny`, `Small`, `Medium`, `Large`. What it measures
depends on where it is used:

| used in | size |
|---|---|
| `Thickness`, `AbsoluteThickness` | 0.5 points |
| `PointSize`, `AbsolutePointSize` | diameter 2 points |
| `Dashing`, `AbsoluteDashing` | 2 points |
| `ImageSize` | 90 pixels (notebook and web figures) |
