---
references:
  - "NIST Digital Library of Mathematical Functions, §18.5.9, §18.9.19 (Gegenbauer polynomials)."
source: src/special_functions/gegenbauer.c
---
**Algorithm.** `builtin_gegenbauer_c` dispatches on the argument count. `geg_two` rewrites `GegenbauerC[n, z]` to `2 ChebyshevT[n, z]/n`, the `lambda → 0` limit of `C_n^lambda/lambda`. `geg_three` handles the full form. With any inexact argument it uses the machine kernels: `sf_machine_gegenbauer` for real input and `sf_machine_gegenbauer_c` for complex. An integer degree runs the three-term recurrence (`geg_rec_r` / `geg_rec_c`). A non-integer degree uses the machine 2F1 series with a Gamma prefactor (`geg_2f1_series`, `geg_prefactor`, and `geg_rgamma`, a reflected `1/Gamma` that is exactly 0 at the poles). arb at 53 bits answers what the double algorithms decline. MPFR input goes to `flint_num_gegenbauer`. The exact rules are: `lambda = 0` gives 0, `n = 0` gives 1, `lambda = 1` gives `ChebyshevU`, and `lambda = 1/2` gives `LegendreP`. An integer `0 <= n <= 400` is expanded by `geg_expand` into the explicit sum `Sum_k (-1)^k (lambda)_{n-k} (2z)^{n-2k}/(k!(n-2k)!)`, which is finite for every `lambda`.

**Data structures.** `Expr` trees for the symbolic polynomial, and raw `double` re/im pairs for the kernels. The kernels are shared with the NDArray map and the `Compile[]` lowering.

**Complexity / limits.** The recurrence is `O(n)` and runs up to `n = 10^7` (`GEG_REC_MAX`). Symbolic expansion is capped at degree 400 (`GEG_EXPAND_MAX`), and larger exact degrees stay unevaluated.
