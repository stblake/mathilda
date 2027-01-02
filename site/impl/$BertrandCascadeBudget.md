---
source: src/calculus/integrate.c
---
**Algorithm.** The variable has no code of its own. `integrate_init` gives it the value `BERTRAND_CASCADE_BUDGET_DEFAULT` (10). `cascade_budget` reads it when the stage starts: a positive number is a limit in seconds, `Infinity` means none, and anything else gives the default. `try_bertrand_cascade` first asks `cascade_gate_bertrand` whether the integrand is algebraic in `x` with square roots of a single base. It then evaluates the method through `run_cascade_decider` under a CPU time limit. The stage for nested radicals reads the same variable.

**Data structures.** One ordinary value on the symbol.

**Complexity / limits.** The limit is CPU time, so it does not depend on machine load. An expired run counts as a decline and Trager's algorithm follows. The symbol has no attributes, so `Block` and plain assignment both work.
