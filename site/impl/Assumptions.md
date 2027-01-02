---
source: src/attr.c
---
**What it is.** An option name: a plain symbol with the attribute `Protected`. The defaults are in
`src/options_builtin.c`.

**Who reads it.** `builtin_simplify` in `src/simp/simp_builtins.c` takes the option value instead of
`$Assumptions`, whose current value `read_dollar_assumptions` reads from the symbol table; an
assumption given as the second argument is joined to `$Assumptions` with `And`. The facts are stored
in an `AssumeCtx` and used by the rules for roots, logarithms, absolute values and trigonometric
functions. `src/refine.c` reads the same option for `Refine`. `src/calculus/integrate.c`,
`src/calculus/series.c` and `src/sum/sum.c` read it for integrals, series and sums.
`comparison_chains_assumptions_call` in `src/common.c` splits chained inequalities in the option
first.
