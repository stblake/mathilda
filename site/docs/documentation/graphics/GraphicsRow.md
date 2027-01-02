# GraphicsRow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GraphicsRow[{g1, g2, ...}, opts...]`**

A Graphics with the graphics gi side by side, each scaled into its own cell (shaped by its AspectRatio); Null or None leaves a cell empty. The options are those of the combined Graphics, so Show can redisplay and restyle it.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= PlotRange[GraphicsRow[{Graphics[Circle[]], Graphics[Disk[]]}]]
Out[1]= {{0.0, 2.1}, {0.0, 1.0}}
```

### Options (1)

```mathematica
In[2]:= Head[Show[GraphicsGrid[{{Graphics[Circle[]], Graphics[Disk[]]}}], Frame -> True]]
Out[2]= Graphics
```

### Applications (8)

Two plots side by side

```mathematica
In[3]:= GraphicsRow[{Plot[Sin[x], {x, 0, 6}], Plot[Cos[x], {x, 0, 6}]}]
Out[3]= -Graphics-
```

Options apply to the whole picture

```mathematica
In[4]:= GraphicsRow[Table[Plot[Sin[x]^k, {x, 0, 6}], {k, 1, 3}], PlotLabel -> "powers of the sine"]
Out[4]= -Graphics-
```

A family of curves as small multiples

```mathematica
In[5]:= GraphicsRow[Table[ParametricPlot[{Cos[t], Sin[k t]}, {t, 0, 2 Pi}], {k, 1, 4}]]
Out[5]= -Graphics-
```

Null leaves an empty place

```mathematica
In[6]:= GraphicsRow[{Plot[x, {x, 0, 1}], Null, Plot[x^2, {x, 0, 1}]}]
Out[6]= -Graphics-
```

The result is a single Graphics object

```mathematica
In[7]:= Head[GraphicsRow[{Plot[x, {x, 0, 1}]}]]
Out[7]= Graphics
```

Each cell is 1 wide, with a gap of 0.1

```mathematica
In[8]:= AbsoluteOptions[GraphicsRow[{Plot[x, {x, 0, 1}], Plot[x^2, {x, 0, 1}]}], PlotRange]
Out[8]= {PlotRange -> {{0.0, 2.1}, {0.0, 0.618034}}}
```

Coordinates are scaled into the cell

```mathematica
In[9]:= InputForm[GraphicsRow[{Graphics[Line[{{0, 0}, {5, 5}}]]}]]
Out[9]= Graphics[{{Line[{{0.0, 0.0}, {1.0, 1.0}}]}}, PlotRange -> {{0.0, 1.0}, {0.0, 1.0}}, AspectRatio -> Automatic]
```

Nothing to draw: stays unevaluated

```mathematica
In[10]:= GraphicsRow[{}]
Out[10]= GraphicsRow[{}]
```

## Implementation notes

**Algorithm.** `layout_list` in `src/graphics/graphics_layout.c` reads the list of cells as one row and
calls `layout_grid`, the routine shared with `GraphicsColumn` and `GraphicsGrid`. Each cell gets width
1, and its height is the aspect ratio of its picture, limited to the range 0.05 to 20; the row is as
high as its tallest cell. `place_cell` finds the plot range of a cell with `gfx_graphic_range`, and
`map_prims` rewrites every coordinate into the cell by a linear map. Axes or a frame of the cell are
drawn as `GrayLevel[0.4]` lines.

**Data structures.** The input and the output are ordinary `Graphics` expressions. The result is a new
list with one sublist per cell, so styles do not leak from one picture to the next, together with a
computed `PlotRange`, `AspectRatio -> Automatic` and the options given by the caller.

**Complexity / limits.** Linear in the number of primitives. Cells are separated by a fixed
`LAYOUT_GAP` of 0.1. Tick labels, plot labels and legends of the cells are not carried over. A cell
that is not a two-dimensional graphic, or an empty list, makes the call return `NULL`.

**Attributes:** `Protected`.

## References

**See also:** [GraphicsColumn](../../graphics/GraphicsColumn/), [GraphicsGrid](../../graphics/GraphicsGrid/), [GraphicsArray](../../graphics/GraphicsArray/), [Graphics](../../graphics/Graphics/), [AspectRatio](../../graphics/AspectRatio/), [List](../../lists-and-iteration/List/), [Frame](../../graphics/Frame/), [Null](../../control-flow/Null/)

- Source: [`src/graphics/graphics_layout.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_layout.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Options

`Options[GraphicsRow]` is empty. Every option given to `GraphicsRow` is passed to the resulting
[`Graphics`](Graphics.md), for example `PlotLabel`, `ImageSize` or `Background`. `Spacings` is accepted and
ignored: the gap is always 0.1 cell widths.

### Notes

`GraphicsRow[{g1, g2, ...}]` combines two-dimensional graphics into one picture, left to right. Each picture is
scaled to the same width and keeps its aspect ratio. Axes and frames are redrawn as plain lines, without
tick labels. The elements must be `Graphics` objects, or `Null`, `None` or `""` for an empty place;
with a `Graphics3D` element the call stays unevaluated.

`GraphicsColumn` stacks pictures and `GraphicsGrid` arranges them in rows and columns. `Show` draws several
graphics in the same coordinates instead.
