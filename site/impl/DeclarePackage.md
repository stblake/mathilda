---
source: src/context.c
---
**Algorithm.** `builtin_declare_package` checks the context name (`DeclarePackage::cxt`) and the list of names (`DeclarePackage::strs`) and
puts the context at the front of `$ContextPath`. Each name becomes a symbol in that context. If the symbol has no definition, it receives a
delayed value, a stub, that calls ``Internal`DeclarePackageLoad``.

Evaluating the symbol, alone or as the head of a call, runs the stub. `builtin_declare_package_load` first removes the stubs of all names
declared for the context (`decl_unstub`), then evaluates `Needs` for it and returns the symbol. The evaluator
continues with the definitions that the package has made. If the file is missing, the messages of `Needs` and `Get` say so and the
symbol stays unevaluated.

**Data structures.** An array of pairs of context and symbol name records the stubs. The stubs are ordinary OwnValues, so the evaluator
has no special case.

**Complexity / limits.** Linear in the number of names. Attribute: `Protected`.
