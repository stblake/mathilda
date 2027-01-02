---
source: src/options_builtin.c
---
**Algorithm.** `builtin_optionq` asks `options_is_option_arg` about its argument, which has been evaluated in the usual way. A `Rule` or `RuleDelayed` passes if its left-hand side is a symbol or a string. A `List` passes if every element passes, so nested lists and the empty list qualify. Everything else, including an association, gives `False`. With a number of arguments other than one a message about the argument count is issued and the call stays unevaluated.

Only the form of the expression is checked. Whether a function knows an option of that name is not looked up.

**Data structures.** None: the argument is read in place.

**Complexity / limits.** Linear in the number of rules, and recursive in the depth of nested lists. Because the argument is evaluated first, a symbol with a value as an option name is replaced by this value; a rule with a number on the left is then no option. Attributes: `Protected`.
