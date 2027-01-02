---
source: src/ml/dist_formula.c
---
**Algorithm.** `UniformDistribution` is an inert head with no evaluation rule. The property functions call `ml_dist_closed_form`, where `fd_read` recognises the interval form (`FD_UNIFORM`) and the box form (`FD_UNIFORM_BOX`). For an interval, `fd_point` builds the density `1/(b-a)` and the CDF `(x-a)/(b-a)` as `Piecewise` expressions, and the quantile `a + (b-a) q`. Mean and median are `(a+b)/2` and the variance is `(b-a)^2/12`.

For a box, `fd_box` gives the density as one over the volume where every coordinate is inside, the CDF as the product of the coordinate CDFs, and the mean as the midpoints. A box has no variance, median or quantile.

`PDF` with machine-number input on an interval is computed in `double` by `ml_pdf_at` in `src/ml/dist.c`. `RandomVariate` computes `a + (b-a) u` from a uniform draw `u`; for a box, `box_randomvariate` uses one draw per coordinate.

**Data structures.** Expressions for the closed forms, the `MlDist` record for machine work.

**Complexity / limits.** Constant work per point, or one step per coordinate for a box. Numeric bounds that are not in increasing order give `UniformDistribution::ordr`. `Protected`.
