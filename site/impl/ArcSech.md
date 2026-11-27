---
source:
  - src/hyperbolic.c
  - src/ndkernels.c
---
**Algorithm.** `builtin_arcsech` (`src/hyperbolic.c`) treats `ArcSech[z]` as `ArcCosh[1/z]`. `ArcSech[1] = 0`. `ArcSech[0] = Infinity`, because the real part of `Log[2/z]` grows without bound. Every infinity gives `I Pi/2`. For an exact integer or rational it evaluates `ArcCosh[1/z]` and keeps the result if no `ArcCosh` remains (`hyp_mentions_head`): `ArcSech[2] = I Pi/3`, `ArcSech[-2] = 2 I Pi/3`, `ArcSech[-1] = I Pi`. An MPFR real in `(0, 1]` uses `mpfr_acosh_recip_op`, `log1p((1 - x + sqrt((1 - x)(1 + x)))/x)`, with no cancelling sum and no rounded `1/x`. Other MPFR values use `mpfr_complex_asech`. A machine real takes `cacosh((1/x) + 0 I)`, keeping a +0 imaginary part so a negative `x` stays on the same side of the cut as `ArcCosh[1/x]`.

**Data structures.** `Expr` trees. The buffer kernel is the escaping `NDKU_ArcSech` in `src/ndkernels.c`, which uses the same real-reciprocal expression. It is on the `ND_LANE_RANGE_U` list, because `ArcSech[1.] = 0.` is a genuine zero from a nonzero argument. `Compile[]` lowers through the descriptor.

**Complexity / limits.** One reciprocal and one `cacosh` per element. The value is real only on `(0, 1]`. On `(1, Infinity)` it is purely imaginary, and on `(-Infinity, 0)` it has an imaginary part `Pi`.
