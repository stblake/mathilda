---
source: src/infinity_rules.c
---
**Algorithm.** `Infinity` is a symbol with no definition of its own. `builtin_directedinfinity` turns `DirectedInfinity[1]` into it, and `FullForm` prints it back in that form. Its meaning is in the functions that receive it. `Plus`, `Times` and `Power` have rules for infinite operands: finite terms are absorbed, signs are multiplied, and undefined combinations give `Indeterminate` with a message. Elementary and special functions return their limits, for example `ArcTan[Infinity] = Pi/2`. Integration, summation and limits treat it as an end point.

**Data structures.** One interned symbol; a negative infinity is the product `-1 Infinity`. A machine array cannot hold it: `NDArray[{1., Infinity}]` stays unevaluated.

**Complexity / limits.** Constant time. It is distinct from the result of a machine overflow, which is `Overflow[]`. Attribute: `Protected`.
