---
source:
  - src/eval.c
  - src/print.c
---
**Algorithm.** `Format` has no evaluator of its own. An assignment `Format[lhs] := rhs` or `Format[lhs, form] := rhs` is intercepted in `eval.c` (via `is_format_target`, before the `Protected` guard) and `install_format_rules` stores the rule pair on the tag returned by `format_target_tag`: an untagged `Format[lhs]` stores `MakeBoxes[lhs, FormatType_] :> Format[rhs, FormatType]` plus the plain `lhs :> rhs`; `OutputForm` stores only the plain rule; any other form only the `MakeBoxes` rule. At print time, `format_value_rewrite` in `print.c` walks the subject's `FormatValues`, matches each plain rule's pattern, checks a trailing `/;` guard on delayed rules, evaluates the bound right-hand side, and reformats the result. A rewrite chain that keeps matching stops with `Format::forml`.

**Data structures.** Rules live as a `Rule` linked list in the symbol's `SymbolDef.format_values` (`symtab_add_format_value`). A global `symtab_format_value_count` lets the printer skip the walk entirely when no format rule exists.

**Complexity / limits.** One pattern-match per rule per printed subexpression that has a format-valued head. Rules affect only display (`ToString`, the REPL, and the named form's renderer); evaluation, `FullForm` and plain `InputForm` never see them.
