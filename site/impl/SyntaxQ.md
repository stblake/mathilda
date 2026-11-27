---
source: src/core.c
---
**Algorithm.** `builtin_syntaxq` (`src/core.c`) requires one string argument (otherwise `SyntaxQ::string` or the argument-count message). The empty string is `False`. A pre-scan skips string literals and tracks nested `(* ... *)` depth, so an unterminated comment is `False` rather than parsing as nothing. The string is then parsed with `parse_statement_sequence`, the statement reader `ToExpression` also uses, with `parse_set_quiet` on so a syntax error is not reported. Any parse failure gives `False`. No statement is evaluated.

**Data structures.** Parsed `Expr` trees, discarded immediately.

**Complexity / limits.** Linear in the length of the string. Only syntax is checked: a well-formed string is `True` whatever it would do when evaluated.
