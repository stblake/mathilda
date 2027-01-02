# Medium

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Medium`**

A medium named size, as in Thickness\[Medium\] or PointSize\[Medium\].

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Thickness[Large]
Out[1]= Thickness[Large]
```

### Applications (4)

A 2 point line, then 7 point dashes

```mathematica
In[2]:= Graphics[{Thickness[Medium], Circle[{0, 0}, 1], Dashing[{Medium, Medium}], Circle[{0, 0}, 0.5]}]
Out[2]= -Graphics-
```

Between the default width and Thick

```mathematica
In[3]:= Plot[Exp[-x^2], {x, -2, 2}, PlotStyle -> Directive[Blue, Thickness[Medium]]]
Out[3]= -Graphics-
```

A picture 360 pixels wide

```mathematica
In[4]:= Plot[Exp[-x^2], {x, -2, 2}, ImageSize -> Medium]
Out[4]= -Graphics-
```

A plain symbol without a value

```mathematica
In[5]:= Head[Medium]
Out[5]= Symbol
```

## Implementation notes

**What it is.** `Medium` is an inert, protected symbol registered in `src/graphics/graphics_init.c`. It
only has a meaning inside a size directive or the `ImageSize` option.

**Who reads it.** `gfx_named_size` in `src/graphics/plot_common.c` returns 2 points for a thickness, 5
points for a point diameter and 7 points for a dash. `gfx_thickness_pts`, `gfx_point_radius_pts` and
`gfx_dash_pts` call it on behalf of the window, PDF and notebook renderers. `parse_image_size` in
`graphics_json.c` reads `ImageSize -> Medium` as 360 pixels.

**Attributes:** `Protected`.

## References

**See also:** [Tiny](../../graphics/Tiny/), [Small](../../graphics/Small/), [Large](../../graphics/Large/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Medium` is a size name between `Small` and `Large`. What it measures depends on where it is used:

| used in | size |
|---|---|
| `Thickness`, `AbsoluteThickness` | 2 points |
| `PointSize`, `AbsolutePointSize` | diameter 5 points |
| `Dashing`, `AbsoluteDashing` | 7 points |
| `ImageSize` | 360 pixels (notebook and web figures) |
