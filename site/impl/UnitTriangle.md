---
source: src/piecewise.c
---
**Algorithm.** `builtin_unittriangle` handles each argument by type:

- Machine numbers use the helper `unittriangle_machine_r`, which returns `1 - |x|` inside `(-1, 1)` and 0 outside. With several machine arguments the product is formed in machine arithmetic.
- Exact and arbitrary-precision real numbers, and exact real constants such as `Pi/4`, are evaluated as `Ramp[1 - Abs[x]]`, so the sign is decided exactly.
- Symbolic arguments are left alone. If some arguments of a product are known and others not, a zero factor gives 0.

The function is even and the product does not depend on the order, so the head is `Orderless`.

**Data structures.** Plain doubles on the machine path. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering. `Integrate` rewrites the head as `Ramp[1 - Abs[x]]` before it splits the range at the corners.

**Complexity / limits.** Constant time per argument. Complex arguments are not evaluated. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.
