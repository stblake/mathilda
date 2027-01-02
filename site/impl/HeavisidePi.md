---
source: src/piecewise.c
---
**Algorithm.** `builtin_heavisidepi` compares the absolute value of each argument with `1/2`:

- Machine numbers use the helper `heavisidepi_machine_r`. It returns 1 inside the open box and 0 outside, and declines exactly at the edge.
- Exact and arbitrary-precision real numbers, and exact real constants, are compared exactly.
- An argument at the edge, or a symbolic one, stays. A factor known to be 0 makes the whole product 0, and factors known to be 1 are dropped.

The result is an exact integer, also for machine input.

**Data structures.** Plain doubles on the machine path; the helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering. `Integrate` rewrites the head as a difference of two `UnitStep` functions. That is allowed because the two edge points do not change an integral.

**Complexity / limits.** Constant time per argument. Complex arguments are not evaluated. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.
