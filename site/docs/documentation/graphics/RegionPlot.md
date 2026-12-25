# RegionPlot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RegionPlot[pred, {x, xmin, xmax}, {y, ymin, ymax}, opts...]`**

Draws the part of a rectangle where pred is True. A list of predicates overlays multiple regions in one Graphics. PlotStyle sets the fill, BoundaryStyle the outline. PlotPoints sets the sampling grid and MaxRecursion limits refinement of crossings.

## Examples

_No verified examples yet for this function._

## Algorithm

contourplot.c — ContourPlot[f, {x, xmin, xmax}, {y, ymin, ymax}, opts...]

Generates iso-contour lines of a 2D function f(x, y) using the marching squares algorithm and returns a Graphics[...] object auto-displayed by the

```text
REPL.  ContourPlot is HoldAll: f and the iterator specs are held unevaluated
```

until x and y are bound to numeric values.

Algorithm:

```text
  1. Evaluate f on a (PlotPoints+1) × (PlotPoints+1) grid.
  2. Choose contour levels: explicit list, or N evenly spaced levels.
  3. Optionally shade each grid cell by its z value (ContourShading).
  4. For each level: run marching squares over the grid, emitting Line[]
     segments.  Saddle cells (states 5 and 10) use the bilinear centre
     value to pick the correct one of the two possible pairings.
  5. Optionally label each level at the midpoint of its first segment.
  6. Wrap everything in Graphics[...] with Plot's default options. 
```

## Implementation notes

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [ScalingFunctions](../../other-advanced/ScalingFunctions/), [Contours](../../other-advanced/Contours/), [ContourStyle](../../other-advanced/ContourStyle/), [Throw](../../control-flow/Throw/), [Abort](../../control-flow/Abort/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
