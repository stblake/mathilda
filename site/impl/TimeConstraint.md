---
source: src/attr.c
---
**What it is.** An option name: a plain symbol with the attribute `Protected`.

**Who reads it.** In `src/simp/simp_builtins.c`, `simp_parse_time_budget` and
`simp_parse_total_budget` turn the value into the limit for one subexpression and for the whole
call; anything that is not a positive number means no limit. The search in
`src/simp/simp_search.c` compares process CPU time with these deadlines and returns its best form.
`src/refine.c` has its own `parse_time_budget`. `src/calculus/integrate.c` arms one deadline per integral and
checks it between the stages of the search; the substitution search in `integrate_derivdivides.c` polls it too. `src/calculus/minimize.c` keeps one
deadline per call and passes the remaining time to the solvers that it uses.
