# GraphicsRow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GraphicsRow[{g1, g2, ...}, opts...]`**

A Graphics with the graphics gi side by side, each scaled into its own cell (shaped by its AspectRatio); Null or None leaves a cell empty. The options are those of the combined Graphics, so Show can redisplay and restyle it.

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

**See also:** [GraphicsColumn](../../graphics/GraphicsColumn/), [GraphicsGrid](../../graphics/GraphicsGrid/), [GraphicsArray](../../graphics/GraphicsArray/), [AspectRatio](../../other-advanced/AspectRatio/), [List](../../other-advanced/List/), [Frame](../../other-advanced/Frame/), [Show](../../graphics/Show/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
