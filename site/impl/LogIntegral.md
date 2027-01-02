---
source: src/special_functions/logintegral.c
references:
  - "NIST DLMF, §6.2 (definition of the logarithmic integral)."
---
**Algorithm.** `builtin_logintegral` evaluates `li(z)` through `li(z) = Ei(Log[z])`.

1. Machine arguments go to compiled kernels: `sf_machine_li` for real numbers and `sf_machine_li_c` for complex ones. They decline at the pole `z = 1`.
2. Any other inexact argument builds `ExpIntegralEi[Log[z]]` and evaluates it, so arbitrary precision comes from `ExpIntegralEi`. If that does not give a number the call stays symbolic.
3. Exact values are `0 -> 0`, `1 -> -Infinity` and `Infinity -> Infinity`. `Indeterminate` gives `Indeterminate`. Other exact arguments stay symbolic.

For a negative real argument `Log` takes its principal value, and the result is complex. A call with the wrong number of arguments gives the message `LogIntegral::argx`.

**Data structures.** Doubles in (re, im) pairs on the machine path. Packed lists, `NDArray`s and `Compile[]` use the same machine kernel.

**Complexity / limits.** One exponential integral per value. `D` gives `1/Log[z]`, and `Integrate` returns this function for `1/Log[x]`. Attributes: `Listable`, `NumericFunction`, `Protected`.
