---
source: src/attr.c
---
**What it is.** The symbol that `Head` returns for an integer. It has the attribute `Protected`, no value and no function.

**Representation.** An integer that fits in 64 bits is stored as a node of type `EXPR_INTEGER`, a larger one as `EXPR_BIGINT`, a GMP number.
Both have the head `Integer`; `MachineIntegerQ` tells them apart. Results are normalised, so a value that fits in 64 bits is always
stored in the small form.

**Who reads it.** The pattern matcher compares the head of a number with the one in `Blank[Integer]` without building an expression.
`Compile` reads `_Integer` in an argument declaration as the type of a 64-bit integer register.
