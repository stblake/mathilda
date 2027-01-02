---
source:
  - src/funcprog.c
  - src/numloop.c
---
**Algorithm.** `builtin_fixedpoint` and `builtin_fixedpointlist` share `fixedpoint_impl`; a flag says whether the last value or the whole list is returned. `parse_fp_opts` reads an optional step count (a non-negative integer or `Infinity`) and the option `SameTest`.

Without these two, `numloop_fixedpoint` is tried first. It runs the iteration on machine numbers if the start value is a machine real and the function is a pure function made of numeric operations, and declines otherwise.

The general iteration is `iter_run` with the callback `fixedpoint_step`: it applies `f` to the last value, evaluates, and compares the result with the value before it, either as `SameQ` does or by evaluating `g[old, new]` and testing for `True`. `Throw`, `Abort` and `Return` raised by `f` end the iteration and are passed on.

**Data structures.** An `ExprBuf`, a growing array of the values; `FixedPointCtx` carries the function and the test.

**Complexity / limits.** One application and one comparison per step. An iteration without a step count is given up after 1000000 applications (`ITER_SAFETY_CAP`) and the call then stays unevaluated. Attributes: `Protected`.
