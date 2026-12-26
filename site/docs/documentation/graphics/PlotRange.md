# PlotRange

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PlotRange`**

A graphics option giving the range of coordinates drawn: Automatic, All, Full, s ({-s, s}; on a plot's dependent axis only), {min, max} (the last axis), or {{xmin, xmax}, {ymin, ymax}\[, {zmin, zmax}\]} with any axis Automatic/All/Full.

**`PlotRange[g]`**

The range the Graphics or Graphics3D g is drawn over, every axis resolved to explicit numbers.

## Examples (2)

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

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
