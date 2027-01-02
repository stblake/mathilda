---
source: src/numeric.c
---
**Algorithm.** `builtin_machinenumberq` accepts two shapes. The first is a real leaf that
`is_machine_real_leaf` approves: node type `EXPR_REAL` and a finite value (`isfinite`). The
second is a complex number, recognised by `is_complex`, whose real and imaginary parts both
pass the same leaf test. Every other argument gives `False`: integers, rationals, MPFR numbers
of any precision, symbols and symbolic expressions. A complex number with one exact and one
machine part is rejected as well.

**Precision.** An MPFR number with exactly 53 bits is still not a machine number. Arithmetic
creates those when a `double` would overflow or lose bits.

**Complexity / limits.** Constant time. A call without exactly one argument stays unevaluated.
Attribute: `Protected`.
