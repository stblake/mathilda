---
references:
  - "F. Johansson et al., Arb: `acb_dirichlet_hardy_z_zero` (Gram/Rosser block isolation and Turing's method)."
source: src/special_functions/zetazero.c
---
**Algorithm.** `builtin_zetazero` never evaluates an exact index. It returns `NULL`, so `ZetaZero[k]` stays symbolic. For a number that is not a nonzero integer (`0`, `2.5`, `1.`), it first emits `ZetaZero::intnz`. The head is `NHoldFirst`, and `N` reaches the value through `numeric_register_held_value("ZetaZero", zz_numeric)`. `zz_numeric` calls `flint_num_zeta_zero`, which wraps arb's `acb_dirichlet_hardy_z_zero`. arb isolates the zeros in Gram/Rosser blocks and counts them with Turing's method, so the k-th zero is certified to be the k-th, then refines it to the requested precision. A machine request is computed at 53 bits and lowered to a machine `Complex`. A negative index gives the conjugate. `ZetaZero[k, t]` (`zz_numeric_above`) estimates the index of the first zero above `t` from the Riemann–von Mangoldt count `theta(t)/pi + 1`. It corrects that estimate against certified zeros with `zz_im_above` and then returns `ZetaZero[j + k - 1]`.

**Data structures.** `Expr` integers for the index, and `acb_t` inside arb.

**Complexity / limits.** The index is an exact integer, so no machine-number argument exists and there is no element-wise NDArray, packed or `Compile[]` kernel. The audit tools' `EXEMPT` lists record this. Without FLINT, the call stays unevaluated under `N`.
