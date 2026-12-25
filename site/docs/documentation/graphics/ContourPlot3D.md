# ContourPlot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ContourPlot3D[f == g, {x, xmin, xmax}, {y, ymin, ymax}, {z, zmin, zmax}, opts...]`**

Draws an implicit surface in a box. A scalar field uses Contours to select levels. A list overlays surfaces. Returns one Graphics3D. Options include PlotPoints, MaxRecursion, Mesh, ContourStyle, ColorFunction and BoxRatios.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Show](../../graphics/Show/), [Contours](../../other-advanced/Contours/), [ContourStyle](../../other-advanced/ContourStyle/), [PlotRange](../../graphics/PlotRange/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_implicit3d.c`](https://github.com/stblake/mathilda/blob/main/tests/test_implicit3d.c)
