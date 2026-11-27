---
source: src/quit.c
---
**Algorithm.** `builtin_exit` validates its argument first: a single non-integer argument emits `Exit::intm` and leaves `Exit[x]` unevaluated, so the message names `Exit`. Otherwise it moves its arguments into a new `Quit[...]` node, which `builtin_quit` then turns into the quit request. The control-flow sites therefore only need to recognise one sentinel head. `Exit[]` ends the session with status 0, and `Exit[n]` with status `n`.

**Data structures.** None of its own: the arguments are moved into the `Quit` node, and the request lives in `src/quit.c`'s globals.

**Complexity / limits.** O(1). It shares all of `Quit`'s behaviour, including `$Epilog`, ending a `-file` script or a `Get`'d file, and being ignored in pipe mode. More than one argument is `Exit::argt`. `Protected`.
