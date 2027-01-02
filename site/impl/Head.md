---
source: src/part.c
---
**Algorithm.** `builtin_head` calls `expr_head`, which returns the head of a compound expression (itself any expression, as `f[x]` is for `f[x][y]`) and a type symbol for an atom: `Integer` for integers of any size, `Real` for machine and arbitrary-precision numbers, `Rational`, `Complex`, `String`, `Symbol`, and `List` or `NDArray` for an array stored in a buffer, depending on how the array presents itself. `Head[expr, h]` wraps the answer as `h[Head[expr]]` and leaves the evaluator to apply `h`.

**Complexity / limits.** Constant time; a packed array is not unpacked. The argument is evaluated first, so `Head[1 + 1]` is `Integer`; use `Head[Unevaluated[1 + 1]]` for the head before evaluation. Calls with no argument or more than two stay unevaluated. Attribute: `Protected`.
