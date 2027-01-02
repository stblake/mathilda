---
source: src/list/reverse.c
---
**Algorithm.** `builtin_reverse` checks the level argument (`reverse_levels_ok`: a positive integer or a list of them) and calls `reverse_rec`. At each level down to the deepest one requested, this builds a new expression with the same head, taking the elements backwards when `should_reverse_at_level` says so and forwards otherwise. Parts below the deepest requested level are shared with the input, not copied. In an association the entries are the elements, and the next level is the value of each entry, so keys are never exchanged with values. `Rational` and `Complex` numbers are atoms and are not entered.

**Data structures.** Ordinary expressions. A packed list or `NDArray` is reversed on its buffer by `ndstruct_reverse`, and other containers such as `LinkedList` have their own version.

**Complexity / limits.** Linear in the number of elements down to the deepest level. Attribute: `Protected`.
