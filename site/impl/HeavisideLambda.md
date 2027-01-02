---
source: src/piecewise.c
---
**Algorithm.** `builtin_heavisidelambda` runs the same code as `UnitTriangle`, under its own name:

- Machine numbers use the helper `unittriangle_machine_r`, which returns `1 - |x|` inside `(-1, 1)` and 0 outside. With several machine arguments the product is formed in machine arithmetic.
- Exact and arbitrary-precision real numbers, and exact real constants, are evaluated as `Ramp[1 - Abs[x]]`, so the sign is decided exactly.
- Symbolic arguments are left alone.

The triangle is continuous. Its values as a generalised function and as an ordinary function agree at every point, and the two heads need no separate rules.

**Data structures.** Plain doubles on the machine path. The helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering. `Integrate` rewrites the head as `Ramp[1 - Abs[x]]` before it splits the range at the corners.

**Complexity / limits.** Constant time per argument. Complex arguments are not evaluated. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.
