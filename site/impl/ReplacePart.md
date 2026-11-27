---
source: src/replace.c
---
**Algorithm.** `builtin_replace_part` dispatches by shape. With two arguments it parses the rules (`parse_single_rule`) into `RawRule`s and runs `replace_part_rec`, which walks the expression keeping the current position path (both the positive and negative index at each level), calls `check_match` at each node to find the first rule whose position spec matches the path (integers, position lists, or patterns), and substitutes the replacement, evaluating it when the rule is delayed. Index 0 is tried only when a rule targets the head. An association is rebuilt by key (`assoc_entry_with_value`, recursing for key paths). The three- and four-argument legacy forms go through `replace_part_legacy`, and a LinkedList through `ll_replace_part`, which copies untouched spans chunk-wise when every position is literal.

**Data structures.** A dynamic array of `RawRule {pos_spec, replacement, delayed}` and a heap `PathElement` array per recursion level; results are rebuilt nodes sharing untouched children by refcount.

**Complexity / limits.** O(nodes x rules) for pattern positions; a literal-position LinkedList is O(copy + rules). A non-existent position is ignored rather than reported, and numbers (`Rational`, `Complex`) are atoms returned unchanged.
