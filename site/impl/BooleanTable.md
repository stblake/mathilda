---
source: src/logic.c
---
**Algorithm.** `builtin_booleantable` finds the variables first. With a second argument it evaluates that argument and reads a list of variables, or a single one (`read_vars`). Without it, `collect_vars` walks the held expression and takes every largest subexpression that is neither a connective (`And`, `Or`, `Not`, `Xor`, `Nand`, `Nor`, `Xnor`, `Implies`, `Equivalent`) nor a truth value, and the result is sorted canonically. If a variable is not a symbol, or there are more than 20, the call stays unevaluated.

For row t of the 2^n rows it builds `Block[{a1 = v1, ..., an = vn}, expr]` and evaluates it; variable i is `True` when bit n-1-i of t is 0. The ordinary evaluator does the work, so `expr` may contain anything. The bit-parallel evaluator of `TautologyQ` is not used here.

**Data structures.** An array of 2^n result expressions.

**Complexity / limits.** 2^n evaluations of the expression. Attributes: `HoldAll`, `Protected`.
