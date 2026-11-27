---
source:
  - src/print.c
  - src/eval.c
---
**Algorithm.** `builtin_makeboxes` (in `print.c`) handles `MakeBoxes[e, form]` when any format rule exists. It finds the innermost symbol head of `e`, walks that symbol's `FormatValues`, keeps only rules whose pattern is a `MakeBoxes[...]` and whose right-hand side is not a `Format[...]` wrapper (those are the printer's own pairs from a `Format` assignment), and returns the first match's bound right-hand side, evaluated if the rule was delayed. Assignments to `MakeBoxes[lhs, form]` are routed by `is_format_target` in `eval.c`; a tagged `s /: MakeBoxes[...] := boxes` lands in `s`'s `FormatValues`.

**Data structures.** The same `Rule` chain as `FormatValues`, matched with a fresh `MatchEnv` per rule.

**Complexity / limits.** There is no box typesetting: the boxes a rule returns are ordinary expressions, never rendered. Without a matching box rule the call is left unevaluated.
