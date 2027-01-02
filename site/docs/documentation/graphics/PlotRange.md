# PlotRange

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PlotRange`**

A graphics option giving the range of coordinates drawn: Automatic, All, Full, s ({-s, s}; on a plot's dependent axis only), {min, max} (the last axis), or {{xmin, xmax}, {ymin, ymax}\[, {zmin, zmax}\]} with any axis Automatic/All/Full.

**`PlotRange[g]`**

The range the Graphics or Graphics3D g is drawn over, every axis resolved to explicit numbers.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= PlotRange[Graphics[Line[{{0, 0}, {1, 2}}]]]
Out[1]= {{0.0, 1.0}, {0.0, 2.0}}
```

### Options (1)

```mathematica
In[2]:= PlotRange[Plot[Sin[x], {x, 0, 3}, PlotRange -> 0.5]]
Out[2]= {{0.0, 3.0}, {-0.5, 0.5}}
```

### Applications (9)

A range for y

```mathematica
In[3]:= Plot[x^3, {x, -2, 2}, PlotRange -> {-1, 1}]
Out[3]= -Graphics-
```

Ranges for x and y

```mathematica
In[4]:= Plot[x^3, {x, -2, 2}, PlotRange -> {{0, 2}, {0, 8}}]
Out[4]= -Graphics-
```

A single number s means -s to s

```mathematica
In[5]:= Plot[1/x, {x, -1, 1}, PlotRange -> 5]
Out[5]= -Graphics-
```

Automatic cuts off the spike at a pole

```mathematica
In[6]:= AbsoluteOptions[Plot[1/x^2, {x, -1, 1}], PlotRange][[1, 2, 2, 2]] < 1000
Out[6]= True
```

Automatic for one axis

```mathematica
In[7]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}, PlotRange -> {Automatic, {0, 10}}], PlotRange]
Out[7]= {PlotRange -> {{0.0, 2.0}, {0.0, 10.0}}}
```

The numbers behind PlotRange -> 3

```mathematica
In[8]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}, PlotRange -> 3], PlotRange]
Out[8]= {PlotRange -> {{0.0, 2.0}, {-3.0, 3.0}}}
```

By default a drawing shows everything

```mathematica
In[9]:= AbsoluteOptions[Graphics[Disk[{1, 1}, 2]], PlotRange]
Out[9]= {PlotRange -> {{-1.0, 3.0}, {-1.0, 3.0}}}
```

A range for the height of a surface

```mathematica
In[10]:= Plot3D[x^2 + y^2, {x, -2, 2}, {y, -2, 2}, PlotRange -> {0, 2}, PlotPoints -> 13, MaxRecursion -> 0]
Out[10]= -Graphics-
```

A margin around a drawing

```mathematica
In[11]:= Graphics[{Line[{{0, 0}, {1, 1}}], Line[{{0, 1}, {1, 0}}]}, PlotRange -> {{-1, 2}, {-1, 2}}]
Out[11]= -Graphics-
```

## Implementation notes

**What it is.** `PlotRange` is an option name; the symbol has no value of its own.

**Who reads it.** `gfx_plot_range_resolve` in `src/graphics/graphics_options.c` turns every accepted form
into one numeric pair per axis. A number or a single pair applies to the last axis, `All` and
`Automatic` fall back to the extent of the data, and equal ends are moved apart by 1 each way.
`gfx_plot_range_rule` rejects other values with `General::prng`. The plot functions call it when they
build their result and `gfx_store_plot_range` writes the numbers into the graphic together with a
padding. The data extent comes from `gfx_prims_extent`, or for curves from a robust band that
ignores runaway samples. The renderers in `render.c`, `render3d.c`, `graphics_export.c` and
`graphics_json.c` then clip to the stored numbers, and `AbsoluteOptions` reports them.

**Attributes:** `Protected`.

## References

**See also:** [Graphics](../../graphics/Graphics/), [Graphics3D](../../graphics/Graphics3D/), [Protected](../../expression-information/Protected/)

- Source: [`src/graphics/graphics_options.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_options.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_plot_range.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot_range.c)

## Notes & additional examples

### Notes

`PlotRange` is an option of the graphics functions. It accepts:

- `All`: show everything.
- `Automatic`: show everything except extreme spikes, such as the values next to a pole.
- a number `s`: from `-s` to `s` on the last axis.
- `{min, max}`: the range of the last axis, y in the plane and z in space.
- `{xrange, yrange}`, or three ranges in space, each `All`, `Automatic`, a number or a `{min, max}` pair.

A value of another form gives the message `General::prng` and is ignored. `AbsoluteOptions[g, PlotRange]`
shows the numbers in use, and `PlotRangePadding` controls the margin around them.
