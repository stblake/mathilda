---
source: src/calculus/integrate.c
---
**Algorithm.** The variable has no code of its own. `integrate_init` gives it the value `GUNTHER_CASCADE_BUDGET_DEFAULT` (2). `try_gunther_cascade` first asks `cascade_gate_gunther` whether the integrand is algebraic in `x` with one radicand and no nested radicals. It then reads the variable with `cascade_budget` and passes the limit to `gu_run`. The search for an answer uses this budget. Rewriting a found answer has a separate limit of 2 seconds.

**Data structures.** One ordinary value on the symbol. An answer with a `RootSum` waits in a slot for each nesting level of `Integrate` (`gu_held_slot`) until Trager's result can be compared with it (`gu_take_held`).

**Complexity / limits.** The limit is CPU time. The symbol has no attributes, so `Block` and plain assignment both work. An explicit `Method -> "GeneralisedGunther"` has its own budget variable.
