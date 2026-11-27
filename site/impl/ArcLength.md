---
source: src/geometry_curves.c
---
**Algorithm.** `builtin_arclength` first separates a `WorkingPrecision` option (`gc_options`), then dispatches on the shape of its arguments.
- **`Line`.** `gc_line_length` unpacks a packed or `NDArray` point list to nested lists, so an int64 buffer stays exact. For a list of point lists it adds the pieces. With machine coordinates, `gc_line_machine` loads the points as a dense `double` matrix (`na_load_matrix`) and adds the segment lengths with an overflow-safe scaled sum of squares. No intermediate expressions are built. Exact coordinates go to `gc_line_exact`, which builds the exact sum of `Sqrt[Σ Δ²]`.
- **`Circle`.** `gc_circle_length` returns `2 Pi r` for a circle. For an ellipse, `gc_ellipse_perimeter` returns `4 b EllipticE[1 - a^2/b^2]`, with `b` the larger semi-axis. A circular arc is `r s`. An elliptical arc is `b (EllipticE[t2, m] - EllipticE[t1, m])`, and `gc_ellipe_phase` reduces a phase that is a multiple of `Pi/2` to complete integrals.
- **Parametric curve.** For `{x1[t], ...}` or a single `f[t]`, `gc_arclength_param` builds the squared speed with `D`, simplifies it, takes the root and simplifies again (`gc_speed`). It then calls `Quiet[Integrate[...]]`. When no closed form is found over a numeric range, or when a bound is inexact or `WorkingPrecision` is given, it falls back to `NIntegrate`. An infinite range is never handed to quadrature.
- **Other regions.** A `Point`, and any region of dimension 2 or more, returns `Undefined` (`gc_region_dim`).

**Data structures.** `Expr` trees for the symbolic paths. A row-major `double` buffer from `na_load_matrix` for the machine polyline.

**Complexity / limits.** The machine polyline is O(n·d) with no allocation per point. Exact polylines build n square roots. The parametric path costs whatever `Integrate` takes to succeed or give up. Over a numeric range with no closed form, the result is the machine `NIntegrate` value rather than an inert integral. A symbolic range keeps the inert `Integrate`.
