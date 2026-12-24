---
references:
  - "S. J. Orfanidis, *Introduction to Signal Processing* (Prentice-Hall, 1996)."
source: src/signal/iirdesign.c
---
**Algorithm.** `notch_peak` reads `{w0, Q}` with `w0q` (`0 < w0 < Pi`, `Q > 0`; otherwise `::spec`) and evaluates scipy's `iirnotch` formulas at `w0` radians per sample: `beta = tan(w0/(2Q))`, `g = 1/(1 + beta)`, denominator `{1, -2 g cos w0, 2g - 1}` and numerator `g {1, -2 cos w0, 1}`, so the zeros are `E^(+-I w0)` on the unit circle. `zpoly_canon` builds each quadratic directly in the evaluator's canonical form (ascending powers, constant first, coefficient `1.0` kept) and stamps the `Plus`/`Times`/`Power` nodes as fixed points with `eval_mark_fixed_point` when the variable has no value, so neither this head nor the evaluator re-canonicalises them; `model_canon` wraps them as `TransferFunctionModel[{{`g {1, -2 cos w0, 1}`, so the zeros are `E^(+-I w0)` on the unit circle}, {{den}}}, z, SamplingPeriod -> 1]` (variable default `\[FormalZ]`).

**Data structures.** Two three-term coefficient arrays and the resulting `Expr`; no buffers.

**Complexity / limits.** Constant time, a few microseconds (the canonical construction avoids an evaluation pass that was most of the cost). Machine precision; `w0` outside `(0, Pi)` or `Q <= 0` issues `NotchFilterModel::spec` and stays unevaluated.
