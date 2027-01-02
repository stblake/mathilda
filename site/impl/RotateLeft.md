---
source: src/list/rotate.c
---
**Algorithm.** `builtin_rotateleft` and `builtin_rotateright` share `rotate_entry`. It checks the arguments and calls `rotate_rec`, which reduces the amount modulo the length, turns it into an offset between 0 and the length minus 1 (negated for a rotation to the right), and builds the new expression by reading element `i` from place `i + offset`, wrapping at the end. With a list of amounts it goes one level down for each entry; with a single amount only the first level is rotated.

**Data structures.** Ordinary expressions with shared elements. A packed list or `NDArray` is rotated on its buffer by `ndstruct_rotate`, which copies whole blocks of memory; this makes rotation a fast way to shift grids in array computations with periodic boundaries.

**Complexity / limits.** Linear in the number of elements at the rotated levels, whatever the amount. An empty list is returned unchanged. Attribute: `Protected`.
