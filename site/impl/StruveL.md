---
references:
  - "NIST Digital Library of Mathematical Functions, §11.2.2 (modified Struve function)."
source: src/special_functions/struvel.c
---
**Algorithm.** `builtin_struvel` first applies `L_nu(0) = 0`. The result is an exact 0 for a real `nu > -1` or a negative half-odd rational order, and `0.` for an inexact negative half-odd order. Next, `sf2_numeric` handles inexact calls. Machine real `nu, z` go to `sf_machine_struve_l`; everything else numeric goes to arb's regularized 1F2 (`flint_num_struvel`), demoted to machine numbers for machine input. An exact negative integer order rewrites to `L_n(z)` plus a Laurent polynomial, through `struve_negative_integer_order`, which `StruveH` shares. An exact half-odd-integer order gives an elementary closed form in `Sinh`/`Cosh` (`sl_half_integer`, which builds the Hankel-type sum `sl_hankel_sum` and the spherical-Bessel term `sl_sph_bessel_i`). Anything else stays symbolic.

**Data structures.** `Expr` trees for the closed forms, raw `double`s in the machine kernel (shared with NDArray/packed and `Compile[]`), and `acb_t` on the arb path.

**Complexity / limits.** A closed form with `O(n)` terms for a half-odd order `n + 1/2`. The arb 1F2 cost grows with `|z|` and with precision.
