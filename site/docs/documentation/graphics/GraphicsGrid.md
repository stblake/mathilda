# GraphicsGrid

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GraphicsGrid[{{g11, g12, ...}, ...}, opts...]`**

A Graphics with the graphics gij laid out in a grid, each in its own cell (a row is as tall as its tallest cell); Null or None leaves a cell empty. Show accepts the result like any Graphics.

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

Two rows and two columns

```mathematica
In[3]:= GraphicsGrid[{{Plot[x, {x, -1, 1}], Plot[x^2, {x, -1, 1}]}, {Plot[x^3, {x, -1, 1}], Plot[x^4, {x, -1, 1}]}}]
Out[3]= -Graphics-
```

A table of Lissajous figures

```mathematica
In[4]:= GraphicsGrid[Table[ParametricPlot[{Sin[m t], Sin[n t + 1]}, {t, 0, 2 Pi}, PlotPoints -> 30, MaxRecursion -> 2], {m, 1, 3}, {n, 1, 3}]]
Out[4]= -Graphics-
```

Short rows are filled with empty places

```mathematica
In[5]:= GraphicsGrid[{{Plot[Sin[x], {x, 0, 6}], Plot[Cos[x], {x, 0, 6}]}, {Plot[Tanh[x], {x, -3, 3}]}}]
Out[5]= -Graphics-
```

Null leaves an empty place

```mathematica
In[6]:= GraphicsGrid[{{Null, Plot[x, {x, 0, 1}]}, {Plot[1 - x, {x, 0, 1}], Null}}]
Out[6]= -Graphics-
```

Partition arranges a list into rows

```mathematica
In[7]:= GraphicsGrid[Partition[Table[Plot[ChebyshevT[n, x], {x, -1, 1}], {n, 1, 6}], 3], PlotLabel -> "Chebyshev polynomials"]
Out[7]= -Graphics-
```

2 cells and a gap of 0.1 in each direction

```mathematica
In[8]:= AbsoluteOptions[GraphicsGrid[{{Plot[x, {x, 0, 1}], Plot[x, {x, 0, 1}]}, {Plot[x, {x, 0, 1}], Plot[x, {x, 0, 1}]}}], PlotRange]
Out[8]= {PlotRange -> {{0.0, 2.1}, {0.0, 1.33607}}}
```

The result is a single Graphics object

```mathematica
In[9]:= Head[GraphicsGrid[{{Plot[x, {x, 0, 1}]}}]]
Out[9]= Graphics
```

Three-dimensional cells are not combined

```mathematica
In[10]:= GraphicsGrid[{{Graphics3D[Line[{{0, 0, 0}, {1, 1, 1}}]]}}]
Out[10]= GraphicsGrid[{{-Graphics3D-}}]
```

## Implementation notes

**Algorithm.** `layout_matrix` in `src/graphics/graphics_layout.c` checks that the argument is a list of
rows, pads short rows with empty cells, and calls `layout_grid`. Every cell has width 1. Its height
is the aspect ratio of its picture, limited to 0.05 to 20, and each row takes the largest height in it.
`place_cell` reads the plot range with `gfx_graphic_range`, draws axes or a frame as `GrayLevel[0.4]`
lines, and centres the picture; `map_prims` copies the primitives with their coordinates mapped
into the cell.

**Data structures.** Ordinary `Graphics` expressions throughout. The output holds one sublist per cell, so
colours and line styles stay inside their cell, and adds `PlotRange`, `AspectRatio -> Automatic` and the
options of the call.

**Complexity / limits.** Linear in the number of primitives of all cells. Cells are separated by 0.1
(`LAYOUT_GAP`). Tick labels, legends and plot labels of the cells are not carried over. A cell that is
neither a two-dimensional graphic nor empty makes the call return `NULL`.

**Attributes:** `Protected`.

## References

**See also:** [GraphicsRow](../../graphics/GraphicsRow/), [GraphicsColumn](../../graphics/GraphicsColumn/), [GraphicsArray](../../graphics/GraphicsArray/), [Graphics](../../graphics/Graphics/), [AspectRatio](../../graphics/AspectRatio/), [List](../../lists-and-iteration/List/), [Frame](../../graphics/Frame/), [Null](../../control-flow/Null/)

- Source: [`src/graphics/graphics_layout.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_layout.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Options

`Options[GraphicsGrid]` is empty. Every option given to `GraphicsGrid` is passed to the resulting
[`Graphics`](Graphics.md), for example `PlotLabel`, `ImageSize` or `Background`. `Spacings` is accepted and
ignored: the gap is always 0.1 cell widths.

### Notes

`GraphicsGrid[{{g11, g12, ...}, {g21, ...}, ...}]` arranges two-dimensional graphics in rows and columns and
returns one `Graphics` object. All cells have the same width; a row is as high as its tallest picture. Axes
and frames are redrawn as plain lines, without tick labels.

For a single row or column use `GraphicsRow` or `GraphicsColumn`, which take a plain list.
