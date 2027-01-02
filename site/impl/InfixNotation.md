---
source: src/notation.c
---
**Algorithm.** `change_notation` passes the two arguments to `compile_infix`, which asks `notation_operator` in `src/parse.c` for the builtin head and the
precedence of the token. Only tokens of the class `OP_NAMED_INFIX` qualify, so `+`, `*` or `.` are rejected with
`InfixNotation::syntax`. The new rule, of kind `NOTATION_INFIX`, is added to the list `notation_rules`, unless the token or the head
already has one.

**Reading.** The parser recognises the operator as before and then calls `notation_infix`, which replaces the builtin head by the declared one while typed
input is read.

**Writing.** `notation_writer` finds the rule for a call with two arguments, and the printers write the token between them, with parentheses
according to the precedence.

**Complexity / limits.** A lookup is linear in the number of declarations. The associativity of the operator cannot be changed. Attributes:
`HoldAllComplete`, `Protected`.
