---
source: src/geometry.c
---
**Algorithm.** `builtin_region_centroid` tries three readers in turn. `geom_curved_centroid` (`geometry_curves.c`) answers `Disk` and `Annulus`: the center, or a closed formula for a sector. The polygon kernel `builtin_region_centroid_core` uses the shoelace sums: with `w_i = x_i y_(i+1) - x_(i+1) y_i` and `2A` the sum of the `w_i`, the centroid is `Sum (x_i + x_(i+1)) w_i/(6A)` and the same with `y`. `geom_region_extra` (`geometry_regions.c`) turns `Rectangle` and `Triangle` into polygons, adds several polygons weighted by area, subtracts holes, and handles exact coordinates that are not rational.

Rational coordinates are summed in exact arithmetic. Any machine number switches the whole sum to `double`.

**Data structures.** `GeomPoints` holds the vertices as GMP rationals and as doubles. Repeated neighbouring vertices are removed first (`geom_dedup_consecutive`).

**Complexity / limits.** Linear in the number of vertices. Fewer than three different vertices, or an area that is exactly zero, leave the call unevaluated. A polygon that crosses itself is summed with signed areas. `Protected`, not `Listable`.
