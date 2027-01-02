---
source: src/power.c
---
`builtin_sqrt` is a thin wrapper: it rewrites `Sqrt[x]` to `Power[x, Rational[1, 2]]` (via `make_rational(1, 2)`) and returns that, letting the full `Power` machinery handle all simplification (exact perfect squares, `Sqrt[8] -> 2 Sqrt[2]` radical extraction, numeric/MPFR evaluation, infinity algebra). `Sqrt` carries `LISTABLE | NUMERICFUNCTION | PROTECTED`.

**How the power is evaluated.** `builtin_power` takes over: exact square roots are found for integers and rationals, square factors are moved out of the radical, a negative number gives a multiple of `I`, a machine number gives a machine number (complex when negative), and an arbitrary-precision number is evaluated with MPFR at its own precision. The parser already writes `Sqrt[x]` as `x^(1/2)`, so no `Sqrt` head appears in results; the printer turns the power `1/2` back into `Sqrt[x]`. A wrong number of arguments gives `Sqrt::argx`.
