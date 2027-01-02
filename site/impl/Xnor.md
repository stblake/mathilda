---
source: src/logic.c
---
**Algorithm.** `builtin_xnor` scans its evaluated arguments once and keeps a parity bit. A literal `True` flips the bit and is dropped; a literal `False` is dropped. Any other argument is compared with those kept so far: an equal one (`expr_eq`) cancels against it, because two equal terms never change the parity.

What is left decides the result. With no argument left it is `True` for an even number of `True` literals and `False` for an odd number. With one argument `e` left it is `!e` for even parity and `e` for odd. With more left, and something dropped or cancelled, the call is rebuilt as `Xnor` of the rest for even parity and as `Xor` of the rest for odd. If nothing changed the call stays unevaluated.

**Data structures.** A temporary array of pointers to the kept arguments; a cancelled entry is set to `NULL`.

**Complexity / limits.** Quadratic in the number of symbolic arguments because of the search for equal ones. Cancelling is structural: `a && b` and `b && a` are not recognised as equal. Attributes: `Orderless`, `Protected`.
