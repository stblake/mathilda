---
source:
  - src/geometry_curves.c
  - src/geometry.c
---
**Algorithm.** `Annulus` is an inert region head. `builtin_annulus` only fills in defaults: `Annulus[]` becomes `Annulus[{0, 0}, {1/2, 1}]`, and `Annulus[c]` keeps the centre `c` with the same radii. Every other form stays as written. The measures live in the geometry heads of `src/geometry.c`, which call hooks in `src/geometry_curves.c`. `gc_annulus` unpacks the centre, the radii and an optional sector `{t1, t2}`, and swaps numeric radii that are out of order. `gc_annulus_area` returns `Pi (r2^2 - r1^2)`, or `s/2 (r2^2 - r1^2)` for a sector. `gc_annulus_perimeter` returns `2 Pi (r1 + r2)`, or `s (r1 + r2) + 2 (r2 - r1)` for a sector. `gc_sector_centroid` places the centroid of a sector along its mid-angle. `geom_curved_member` tests `r1 <= |p - c| <= r2` plus the sector angle, and returns a condition for a symbolic point. The span `s` comes from `gc_span`: `|t2 - t1|`, capped at `2 Pi` when the difference is numeric.

**Data structures.** A `GcAnnulus` struct of borrowed pointers `{c, r1, r2, t1, t2}` into the expression. Results are built as `Expr` trees and evaluated, and centroid coordinates are passed through `Simplify`.

**Complexity / limits.** Every measure is O(1) symbolic arithmetic. The centre must be a 2-element list, so the region is planar only. Symbolic radii are taken as given, assumed positive and ordered. The head is not an element-wise numeric map, so it has no `NDArray` or `Compile[]` surface. This is documented as exempt in the source header.
