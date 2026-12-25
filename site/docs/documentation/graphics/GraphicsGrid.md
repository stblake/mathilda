# GraphicsGrid

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GraphicsGrid[{{g11, g12, ...}, ...}, opts...]`**

A Graphics with the graphics gij laid out in a grid, each in its own cell (a row is as tall as its tallest cell); Null or None leaves a cell empty. Show accepts the result like any Graphics.

## Examples (2)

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

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [GraphicsRow](../../graphics/GraphicsRow/), [GraphicsColumn](../../graphics/GraphicsColumn/), [GraphicsArray](../../graphics/GraphicsArray/), [AspectRatio](../../other-advanced/AspectRatio/), [List](../../other-advanced/List/), [Frame](../../other-advanced/Frame/), [Show](../../graphics/Show/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
