---
source: src/geometry_curves.c
---
**What it is.** `Disk` is an inert, `Protected` head registered in `src/graphics/graphics_init.c`. It has no evaluation rule; other functions read its arguments.

**Algorithm.** As a region it is handled in `src/geometry_curves.c`. `gc_disk_area` gives `Pi r^2`, `Pi a b` for an ellipse, and `s r^2/2` for a sector of angle `s`, where `s` is the size of the angle difference, at most `2 Pi`. `geom_curved_centroid` gives the center, or the sector formula `c + 2 r Sin[h]/(3 h) {Cos[m], Sin[m]}` with half angle `h` and middle angle `m`. `geom_curved_member` compares the squared distance from the center with the squared radius, scales an ellipse to the unit disk first, and for a symbolic point returns the inequality.

`NIntegrate` (`nint_region.c`) changes to polar coordinates, so the boundary is a coordinate line and a singularity at the center is removed. `Integrate`, `NMinimize` and the related optimizers turn the region into inequalities.

As a primitive it is drawn filled by `src/graphics/render.c` and written by `graphics_export.c` and `graphics_json.c`.

**Complexity / limits.** Constant work per call. A center that is not `{x, y}` or a radius that is not real leaves the measure functions unevaluated.
