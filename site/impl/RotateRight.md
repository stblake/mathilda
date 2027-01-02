---
source: src/list/rotate.c
---
**Algorithm.** `builtin_rotateright` is `rotate_entry` with the direction set to the right. The amount is checked, and `rotate_rec` reduces it modulo the length and negates it, giving an offset between 0 and the length minus 1; element `i` of the result is then read from place `i + offset` of the input, wrapping at the end. A list of amounts is applied level by level, one entry for each level; with a single amount only the first level is rotated. An association is rotated by its entries.

**Data structures.** Ordinary expressions with shared elements. A packed list or `NDArray` is rotated on its buffer by `ndstruct_rotate`, which copies whole blocks of memory.

**Complexity / limits.** Linear in the number of elements at the rotated levels, whatever the amount. A symbolic amount leaves the call unevaluated, and a number that is not an integer does so with the message `RotateRight::rspec`. Attribute: `Protected`.
