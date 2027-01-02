---
source: src/boxes.c
---
**Algorithm.** `builtin_toboxes` calls `layout`, which reads the form and the option `KeepExpression` and starts the recursive function `walk`. For each
node, `walk` first tries the user's `Format` and `MakeBoxes` definitions, then notation rules, and then `function_box`, which has cases for
operators, powers, fractions, roots, integrals, sums, matrices and display wrappers. Atoms become strings. Parentheses are added by
comparing the precedence of a part with that of its parent. In `TraditionalForm` function names and brackets follow mathematical custom,
and the result is wrapped in a `FormBox`.

With `KeepExpression -> True`, `with_original` adds the expression and a SHA-256 fingerprint of both boxes and expression. The reader uses the stored
expression only if the fingerprint still matches.

**Data structures.** Boxes are ordinary expressions.

**Complexity / limits.** About linear in the size of the expression. A wrong form or option value gives a message and the call stays unevaluated.
Attribute: `Protected`.
