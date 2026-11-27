---
source:
  - src/infinity_rules.c
  - src/complex.c
---
**Algorithm.** `builtin_directedinfinity` (`src/infinity_rules.c`, registered in `complex_init`, `src/complex.c`) normalises the direction:

- `DirectedInfinity[]` gives `ComplexInfinity`.
- An `Indeterminate` direction gives `Indeterminate`.
- A finite numeric direction `z` (`finite_numeric`: a numeric quantity that is not itself infinite) is replaced by `Sign[z]`, which is evaluated:
  - an integer sign of `0`, `1` or `-1` gives `ComplexInfinity`, `Infinity` or `-Infinity`;
  - any other unit number `u` gives `u Infinity`.
- A `Sign` that stays unevaluated, or a symbolic direction, leaves the call alone.

So `DirectedInfinity[1 + I]` becomes `((1 + I)/Sqrt[2]) Infinity`, and `DirectedInfinity[Sqrt[2] - Pi]` becomes `-Infinity`, because `Sign` certifies the sign of the constant.

**Data structures.** There is no separate infinity type. `Infinity` is `DirectedInfinity[1]` (`FullForm` shows it), and `c Infinity` is a `Times` that the arithmetic folds back into `DirectedInfinity[c]`. The same file holds `INF_ROWS`, the per-head table of limits along each direction that every `NumericFunction` consults (for example `ArcSinh[I Infinity] = Infinity`). It also holds the pole rule, which answers an inexact argument that lands on a pole (`Cot[0.]`) with the exact call's infinity.

**Complexity / limits.** One `Sign` evaluation per call. A direction whose sign cannot be certified (a symbol, an undecidable constant) stays as `DirectedInfinity[z]`. Attributes: `Protected`.
