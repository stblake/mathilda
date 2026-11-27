---
source:
  - src/core.c
  - src/numeric.c
---
**Algorithm.** `Underflow[]` is a symbolic result. `Underflow` is `Protected` (`src/attr.c`) and has its docstring set in `system_constants_init` (`src/core.c`). `numeric_underflow_if_zero` (`src/numeric.c`) produces it when an arbitrary-precision computation of a nonzero quantity comes back as an MPFR zero below the exponent range, as in `Exp[-10.^10]`. It issues `General::unfl` through the message funnel and keeps a real sign as `-Underflow[]`. A machine result that only underflows a double is promoted to an extended-exponent number instead (`Exp[-800.]` is `3.66787*10^-348`).

**Data structures.** A zero-argument call, with its arithmetic given by hooks in `src/numeric.c`:

- **`Times`** (`numeric_underflow_times`): a machine factor makes the product a machine `0.`. An exact or MPFR real factor leaves `Underflow[]` and keeps its sign (`-3 Underflow[]` is `-Underflow[]`). An exact `0` gives `0`, and `Overflow[]` gives `Indeterminate`.
- **`Plus`**: an inexact numeric term absorbs it (`1. + Underflow[]` is `1.`), while an exact term leaves the sum symbolic.
- **`Power`**: a positive exact exponent keeps `Underflow[]`, and a negative one gives `Overflow[]`.
- **`N`**: `N[Underflow[]]` is `0.`.

**Complexity / limits.** It is not `0`: `Underflow[] == 0` is `False`, `Sign[Underflow[]]` is `1`, and `Underflow[] > 0` is `True`. Exact arithmetic on it stays symbolic, because the true value is unknown beyond being nonzero and tiny.
