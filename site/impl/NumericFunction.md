---
source: src/attr.c
---
**What it is.** An attribute name that `string_to_attribute` in `src/attr.c` maps to the flag
`ATTR_NUMERICFUNCTION`. Arithmetic, elementary and special functions receive it when their
modules register them.

**Where it is read.** `is_numeric_quantity` in `src/core.c`, the test behind `NumericQ`, accepts a call
if the head has the flag and every argument is numeric; `is_numeric_argument` also allows lists
of numbers, for functions with parameter lists. In `src/numeric.c` the flag decides whether an
approximate number in a sum or product makes the arguments of a neighbouring call approximate,
so `x[1]` keeps its exact index while `Sin[2]` becomes a number. The evaluator uses it to select
calls that can be evaluated in arbitrary precision and cached.
