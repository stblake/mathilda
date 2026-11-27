---
source: src/geometry_curves.c
---
**Algorithm.** `builtin_regionmeasure` returns the measure of a region in its own dimension.
- **`Point`.** `gc_point_count` returns the counting measure: 1 for a single point, n for a list of n points.
- **`Polygon`, `Rectangle`, `Triangle`.** The measure is the evaluated `Area`.
- **`Line`, `Circle`.** The call is forwarded to `builtin_arclength`.
- **`Disk`, `Annulus`.** `gc_area_of` gives `Pi a b`, `Pi (r2^2 - r1^2)` or the sector forms.

The two-argument form `RegionMeasure[reg, d]` is accepted only when `d` equals the region's own dimension (`gc_measure_dim`): 0 for points, 1 for curves, 2 for planar regions. The measure is then evaluated with `gc_call_measure`. Any other `d` leaves the call unevaluated.

**Data structures.** No state of its own. It dispatches on the region's head and reuses the `Area` and `ArcLength` machinery and the `GcAnnulus` unpacking.

**Complexity / limits.** The cost is that of the underlying `Area` or `ArcLength` call. Regions without a measure rule here, such as `Ball[]`, stay unevaluated. There is no lower-dimensional measure of a higher-dimensional region (`RegionMeasure[Line[...], 2]` is unevaluated).
