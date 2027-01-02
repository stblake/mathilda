# GraphicsColumn

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GraphicsColumn[{g1, g2, ...}, opts...]`**

A Graphics with the graphics gi stacked top to bottom, each in its own cell; see GraphicsRow.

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

One plot above the other

```mathematica
In[3]:= GraphicsColumn[{Plot[Sin[x], {x, 0, 10}], Plot[Cos[x], {x, 0, 10}]}]
Out[3]= -Graphics-
```

Curves with a common x range line up

```mathematica
In[4]:= GraphicsColumn[Table[Plot[BesselJ[n, x], {x, 0, 20}], {n, 0, 2}]]
Out[4]= -Graphics-
```

With frames and a title

```mathematica
In[5]:= GraphicsColumn[{Plot[Exp[-x] Sin[6 x], {x, 0, 4}, Frame -> True], Plot[Exp[-x], {x, 0, 4}, Frame -> True]}, PlotLabel -> "signal and envelope"]
Out[5]= -Graphics-
```

An empty string leaves a gap

```mathematica
In[6]:= GraphicsColumn[{Plot[x, {x, 0, 1}], "", Plot[x^2, {x, 0, 1}]}]
Out[6]= -Graphics-
```

Two heights of 0.618 and a gap of 0.1

```mathematica
In[7]:= AbsoluteOptions[GraphicsColumn[{Plot[x, {x, 0, 1}], Plot[x^2, {x, 0, 1}]}], PlotRange]
Out[7]= {PlotRange -> {{0.0, 1.0}, {0.0, 1.33607}}}
```

A row inside a column

```mathematica
In[8]:= GraphicsColumn[{GraphicsRow[{Plot[x, {x, 0, 1}], Plot[x^2, {x, 0, 1}]}], Plot[x^3, {x, 0, 1}]}]
Out[8]= -Graphics-
```

Symbols are not graphics: stays unevaluated

```mathematica
In[9]:= GraphicsColumn[{a, b}]
Out[9]= GraphicsColumn[{a, b}]
```

The result is a single Graphics object

```mathematica
In[10]:= Head[GraphicsColumn[{Plot[x, {x, 0, 1}]}]]
Out[10]= Graphics
```

## Implementation notes

**Algorithm.** `GraphicsColumn` uses `layout_list` in `src/graphics/graphics_layout.c`, which turns the
list into a grid with one cell per row, and then the shared `layout_grid`. Every cell is 1 wide. The
height of a row is the aspect ratio of the picture in it, limited to 0.05 to 20, and rows are
separated by `LAYOUT_GAP`, 0.1. The first picture is placed at the top. `place_cell` reads the plot range
of each picture, and `map_prims` rescales all its coordinates.

**Data structures.** Ordinary `Graphics` expressions. Each cell becomes its own sublist of primitives in
the result, followed by the total `PlotRange`, `AspectRatio -> Automatic` and the caller's options.

**Complexity / limits.** Linear in the number of primitives. The axes of a cell are drawn as grey lines
without ticks, and legends and labels of the cells are dropped. Three-dimensional graphics, symbols
and an empty list leave the call unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [GraphicsRow](../../graphics/GraphicsRow/), [GraphicsGrid](../../graphics/GraphicsGrid/), [GraphicsArray](../../graphics/GraphicsArray/), [Graphics](../../graphics/Graphics/), [AspectRatio](../../graphics/AspectRatio/), [List](../../lists-and-iteration/List/), [Frame](../../graphics/Frame/), [Null](../../control-flow/Null/)

- Source: [`src/graphics/graphics_layout.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_layout.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Options

`Options[GraphicsColumn]` is empty. Every option given to `GraphicsColumn` is passed to the resulting
[`Graphics`](Graphics.md), for example `PlotLabel`, `ImageSize` or `Background`. `Spacings` is accepted and
ignored: the gap is always 0.1 cell widths.

### Notes

`GraphicsColumn[{g1, g2, ...}]` combines two-dimensional graphics into one picture, top to bottom. All
pictures get the same width and keep their own aspect ratio, so plots with the same x range can be
compared vertically. Axes and frames are redrawn as plain lines, without tick labels.

The result is a `Graphics` object, so it can be a cell of another layout.
