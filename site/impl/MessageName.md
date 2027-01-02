---
source: src/message.c
---
**Algorithm.** The parser reads `s::tag` as `MessageName[s, "tag"]` (`src/parse.c`). An assignment to it is stored as a rule of
`MessageName`, and evaluating the name applies that rule.

`builtin_messagename` covers one more case. For the tag `usage` of a builtin symbol it returns the documentation string from the
symbol table. For all other names it declines, so the rules are tried, and a name without a rule stays
unevaluated.

**Use by other functions.** `Message` looks up the text with `MessageName[s, "tag"]` and then with `General` as the symbol. `spec_covers` in
`src/message.c` compares message names for `Quiet` and `Check`; `General::tag` covers the tag under every
symbol. `symtab_clear_messages` removes the messages of a symbol when `ClearAll` clears it.

**Complexity / limits.** One rule lookup. Attributes: `HoldFirst`, `Protected`, so the symbol is not
evaluated.
