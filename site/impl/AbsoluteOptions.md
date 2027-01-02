---
source: src/graphics/graphics_layout.c
---
**Algorithm.** `builtin_absoluteoptions` in `src/graphics/graphics_layout.c` takes one or two arguments.
It works out the displayed range with `gfx_graphic_range` (`graphics_options.c`): a stored `PlotRange` is
resolved by `gfx_plot_range_resolve`, and missing or `Automatic` parts come from `gfx_prims_extent`, which
walks the primitives and collects their extent. It then rebuilds the graphic with that explicit
`PlotRange` and passes it on to `Options`, together with the second argument when there is one.

**Data structures.** The graphic is an ordinary expression, and the result is a list of rules. Ranges are
pairs of machine numbers, one pair per axis, so a `Graphics3D` object gives three.

**Complexity / limits.** Linear in the number of primitives. No option other than `PlotRange` is
computed: tick positions, colours and sizes chosen during drawing are not reported. For an argument that
is not a graphic the call returns whatever `Options` returns, normally an empty list.
