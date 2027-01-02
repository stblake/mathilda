---
source: src/attr.c
---
**What it is.** An option name: a plain symbol with the attribute `Protected`. It has no value and no
function of its own, and there is no table of all methods. Each function parses the setting
itself and compares it with its own list of names.

**Examples.** `method_from_string` in `src/calculus/integrate.c` maps about fifty names to the
algorithms of `Integrate`. `src/numerical_calculus/nint_options.c` reads the rules and suboptions of
`NIntegrate`, and `src/linalg/linsolve.c` the solvers of `LinearSolve`. `src/common.c` has small
helpers that recognise a `Method` rule among the arguments.

**Defaults.** `src/options_builtin.c` registers `Method -> Automatic` for most of these functions, so
that `Options[f]` shows it.
