# RegionPlot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RegionPlot3D[pred, {x, xmin, xmax}, {y, ymin, ymax}, {z, zmin, zmax}, opts...]`**

Plots the boundary of the part of a box where pred is True. A list overlays regions in one Graphics3D. Options include PlotPoints, MaxRecursion, PlotStyle, Mesh, ColorFunction, BoxRatios and Lighting.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [PlotRange](../../graphics/PlotRange/), [Max](../../data-structures/Max/), [Min](../../data-structures/Min/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_implicit3d.c`](https://github.com/stblake/mathilda/blob/main/tests/test_implicit3d.c)
