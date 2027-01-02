---
source: src/notation.c
---
**Algorithm.** `change_notation` implements all four notation functions. `compile_pair` matches the declaration against a small set of literal shapes and
fills in a `NotationRule`: the kind (angle brackets, parentheses, neighbours, superscript, prefix, grid, coordinate), the token, the
head, the precedence, and flags for reading and writing. A rule that overlaps an existing one is rejected.

**Reading.** The parser asks `notation_reader` and its relatives whether a token has a rule. They answer only while `notation_set_reading` has switched
notation on, which the command line, script files, `ToExpression` and `MakeExpression` do around each parse. Library files and `Get` read plain
syntax. No user function is called during reading.

**Writing.** The printers, the LaTeX writer and the box builder call `notation_writer` to find a rule for the head and the number of
arguments.

**Data structures.** A linked list of rules. `Block` saves and restores it with `notation_save` and `notation_restore`.

**Complexity / limits.** A lookup is linear in the number of declarations. Attributes: `HoldAllComplete`, `Protected`.
