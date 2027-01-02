# GraphicsArray

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GraphicsArray[{g1, g2, ...}] / GraphicsArray[{{g11, ...}, ...}]`**

Obsolete: GraphicsRow for a list and GraphicsGrid for a matrix (with GraphicsArray::obs).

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

A plain list gives a row; a message says the name is obsolete

```mathematica
In[3]:= GraphicsArray[{Plot[Sin[x], {x, 0, 6}], Plot[Cos[x], {x, 0, 6}]}]
Out[3]= -Graphics-
```

A matrix gives a grid, here one column

```mathematica
In[4]:= GraphicsArray[{{Plot[x, {x, 0, 1}]}, {Plot[x^2, {x, 0, 1}]}}]
Out[4]= -Graphics-
```

The same result as GraphicsRow

```mathematica
In[5]:= Quiet[GraphicsArray[{Plot[x, {x, 0, 1}]}]] === GraphicsRow[{Plot[x, {x, 0, 1}]}]
Out[5]= True
```

And as GraphicsGrid

```mathematica
In[6]:= Quiet[GraphicsArray[{{Plot[x, {x, 0, 1}]}}]] === GraphicsGrid[{{Plot[x, {x, 0, 1}]}}]
Out[6]= True
```

Cells of width 1 and a gap of 0.1

```mathematica
In[7]:= Quiet[AbsoluteOptions[GraphicsArray[{{Plot[x, {x, 0, 1}], Plot[x, {x, 0, 1}]}}], PlotRange]]
Out[7]= {PlotRange -> {{0.0, 2.1}, {0.0, 0.618034}}}
```

Options apply to the whole picture

```mathematica
In[8]:= Quiet[GraphicsArray[{Plot[x, {x, 0, 1}], Plot[1 - x, {x, 0, 1}]}, PlotLabel -> "two lines"]]
Out[8]= -Graphics-
```

Null leaves an empty place

```mathematica
In[9]:= Quiet[GraphicsArray[{Plot[x^2, {x, 0, 1}], Null, Plot[x^3, {x, 0, 1}]}]]
Out[9]= -Graphics-
```

Numbers are not graphics: stays unevaluated

```mathematica
In[10]:= Quiet[GraphicsArray[{1, 2}]]
Out[10]= GraphicsArray[{1, 2}]
```

## Implementation notes

**Algorithm.** `builtin_graphicsarray` in `src/graphics/graphics_layout.c` sends the message
`GraphicsArray::obs` and looks at the first argument. If its elements are lists it calls
`layout_matrix`, the routine behind `GraphicsGrid`; otherwise it calls `layout_list` for a row, as
`GraphicsRow` does. Both end in `layout_grid`, which gives every cell width 1, sets each row height to the
tallest picture, and places the pictures with `place_cell` and `map_prims`.

**Data structures.** The same as for the other layout functions: each cell is a `Graphics` expression, and
the result is one `Graphics` with a sublist of rescaled primitives for each cell, a computed `PlotRange`
and the options of the call.

**Complexity / limits.** Linear in the number of primitives. The gap between cells is fixed at 0.1. The
limits are those of `GraphicsGrid`: two-dimensional cells only, axes shown as plain lines, no legends or
tick labels.

**Attributes:** `Protected`.

## References

**See also:** [GraphicsRow](../../graphics/GraphicsRow/), [GraphicsColumn](../../graphics/GraphicsColumn/), [GraphicsGrid](../../graphics/GraphicsGrid/), [Graphics](../../graphics/Graphics/), [AspectRatio](../../graphics/AspectRatio/), [List](../../lists-and-iteration/List/), [Frame](../../graphics/Frame/), [Null](../../control-flow/Null/)

- Source: [`src/graphics/graphics_layout.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_layout.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)

## Notes & additional examples

### Options

`GraphicsArray` has no options of its own. Options are passed to the resulting
[`Graphics`](Graphics.md); `Spacings` is accepted and ignored.

### Notes

`GraphicsArray` is an older name kept so that existing input works. It prints the message
`GraphicsArray::obs` and then acts as `GraphicsRow` for a list of graphics or `GraphicsGrid` for a matrix.
Use those two functions in new work; `Quiet` hides the message.
