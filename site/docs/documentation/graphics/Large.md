# Large

!!! warning "Status: Partial"
    implemented with documented limitations or caveats; some argument forms fall through to symbolic/unevaluated output.

## Description

**`Large`**

A large named size, as in Thickness\[Large\] or PointSize\[Large\].

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Thickness[Large]
Out[1]= Thickness[Large]
```

### Applications (4)

Large is the width behind Thick

```mathematica
In[2]:= Thick
Out[2]= Thickness[Large]
```

12 point dashes, then short dashes with large gaps

```mathematica
In[3]:= Graphics[{Dashing[{Large, Large}], Line[{{0, 0}, {1, 0}}], Dashing[{Small, Large}], Line[{{0, 1}, {1, 1}}]}]
Out[3]= -Graphics-
```

The same as PlotStyle -> Thick

```mathematica
In[4]:= Plot[1/(1 + x^2), {x, -4, 4}, PlotStyle -> Thickness[Large]]
Out[4]= -Graphics-
```

A picture 576 pixels wide

```mathematica
In[5]:= Plot[1/(1 + x^2), {x, -4, 4}, ImageSize -> Large]
Out[5]= -Graphics-
```

## Implementation notes

**What it is.** `Large` is an inert, protected symbol registered in `src/graphics/graphics_init.c`.
`Thick` is defined as `Thickness[Large]`.

**Who reads it.** `gfx_named_size` in `src/graphics/plot_common.c` returns 3 points for a thickness, 8
points for a point diameter and 12 points for a dash. The three converters `gfx_thickness_pts`,
`gfx_point_radius_pts` and `gfx_dash_pts` pass the result to the window, PDF and notebook renderers,
so a named size is the same in all of them. `ImageSize -> Large` is read by `parse_image_size` in
`graphics_json.c` as 576 pixels.

**Attributes:** `Protected`.

## References

**See also:** [Tiny](../../graphics/Tiny/), [Small](../../graphics/Small/), [Medium](../../graphics/Medium/)

- Source: [`src/graphics/plot_common.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/plot_common.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Large` is the largest of the four size names. What it measures depends on where it is used:

| used in | size |
|---|---|
| `Thickness`, `AbsoluteThickness` | 3 points |
| `PointSize`, `AbsolutePointSize` | diameter 8 points |
| `Dashing`, `AbsoluteDashing` | 12 points |
| `ImageSize` | 576 pixels (notebook and web figures) |
