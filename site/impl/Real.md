---
source: src/io/read.c
---
**What it is.** A symbol with two uses and no function of its own.

**Head.** `Head` returns `Real` for a machine number, stored as a `double` in a node of type `EXPR_REAL`, and for an arbitrary-precision
number, an MPFR value in a node of type `EXPR_MPFR`. The pattern `_Real` therefore matches both. `MachineNumberQ` tells
them apart. `Compile` reads `_Real` in an argument declaration as the type of a machine number.

**Type for reading.** `type_from_symbol` in `src/io/read.c` maps the symbol to the reader `RT_REAL` for `Read` and `ReadList`. It accepts an
optional sign, digits, a decimal point and an exponent written with `E` or `e`, and always gives an approximate number. The type `Number`
gives an integer if the text has neither a point nor an exponent.
