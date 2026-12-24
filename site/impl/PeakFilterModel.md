---
references:
  - "S. J. Orfanidis, *Introduction to Signal Processing* (Prentice-Hall, 1996)."
source: src/signal/iirdesign.c
---
**Algorithm.** `notch_peak` reads `{w0, Q}` with `w0q` (`0 < w0 < Pi`, `Q > 0`; otherwise `::spec`) and evaluates scipy's `iirpeak` formulas at `w0` radians per sample: `beta = tan(w0/(2Q))`, `g = 1/(1 + beta)`, denominator `{1, -2 g cos w0, 2g - 1}` and numerator `(1 - g) {1, 0, -1}`, zeros at `z = +-1`; the denominator is the notch's, so the two designs sum to 1. `zpoly_canon` builds each quadratic directly in the evaluator's canonical form (ascending powers, constant first, coefficient `1.0` kept) and stamps the `Plus`/`Times`/`Power` nodes as fixed points with `eval_mark_fixed_point` when the variable has no value, so neither this head nor the evaluator re-canonicalises them; `model_canon` wraps them as `TransferFunctionModel[{{`(1 - g) {1, 0, -1}`, zeros at `z = +-1`; the denominator is the notch's, so the two designs sum to 1}, {{den}}}, z, SamplingPeriod -> 1]` (variable default `\[FormalZ]`).

**Data structures.** Two three-term coefficient arrays and the resulting `Expr`; no buffers.

**Complexity / limits.** Constant time. Machine precision; an invalid `{w0, Q}` issues `PeakFilterModel::spec`.
