---
source:
  - src/calculus/integrate.c
  - src/internal/bronstein/Pipeline.m
---
**Algorithm.** `$BronsteinCascadeBudget` is a plain variable with no builtin. At init, `integrate_init` sets its OwnValue to `BRONSTEIN_CASCADE_BUDGET_DEFAULT` (10). `cascade_budget` reads it on each use: a positive number is seconds, `Infinity` is no limit, and anything else falls back to the default. It is read at two sites.
- **The cascade stage.** `try_bronstein_cascade` runs behind `cascade_gate_bronstein`, which requires a radical whose radicand contains a `Log`/`Exp` kernel of `x`. The method runs under ``TimeConstrained[Integrate`Bronstein[f, x], budget, ...]`` through `run_cascade_decider`. An expiry sets `bronstein_expired`. If no later elementary stage closes the integrand, `try_cascade_resumed("Integrate`Bronstein", ...)` reruns it unbudgeted at stage `17b`, at the outermost `Integrate` only.
- **The Linearity whole-integrand decision.** When `Linearity` produced a special-function answer for an integrand with a radical, `lin_whole_decision` tries Bronstein on the whole integrand under the same budget. An expiry there keeps the special answer, so this site has no resume.

In `Pipeline.m`, `brPresentable` limits its optional real-form presentation step, so that a slow presentation cannot use up this budget and lose a verified answer.

**Data structures.** One OwnValue on the symbol, plus the cascade's local `bronstein_expired` flag.

**Complexity / limits.** One symbol evaluation per read. Wall-clock semantics, as for `$TragerCascadeBudget`. An explicit `Method -> "Bronstein"` is never budgeted. The symbol has no attributes, so `Block` scopes a change.
