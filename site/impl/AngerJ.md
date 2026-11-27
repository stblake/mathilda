---
references:
  - "NIST Digital Library of Mathematical Functions, §11.10 (Anger–Weber functions)."
source: src/special_functions/angerweber.c
---
**Algorithm.** `builtin_angerj` calls the shared `anger_weber(res, 0)`. First, `sf2_numeric` tries the numeric routes. A machine-real call goes to `sf_machine_anger_weber`, which uses the power series for small `|z|` and, further out, `BesselJ` plus a Gauss–Legendre quadrature of the Laplace-type integral. Every other inexact call (arbitrary precision or complex) goes to `aw_arb` → `flint_num_anger_weber`, which writes the function as two regularized 1F2 functions in arb. If no numeric route applies, the exact rules run. An exact integer order rewrites to `BesselJ[n, z]`. At `z = 0`, an exact numeric order evaluates `Sin[nu Pi]/(nu Pi)`, and a symbolic order gives `Sinc[nu Pi]`. Any other exact call stays unevaluated. The derivative rule `D[AngerJ[nu, z], z] = (AngerJ[nu-1, z] - AngerJ[nu+1, z])/2` is stated in the docstring and lives with the other derivative rules.

**Data structures.** Plain `Expr` trees. The machine kernel works on raw `double`s and is the same helper that the NDArray/packed map and the `Compile[]` lowering call, so the scalar, buffer and compiled answers agree bit for bit. The arb route uses `acb` balls at the precision of the arguments.

**Complexity / limits.** A machine evaluation costs a fixed amount: a series, or a Bessel call plus a fixed-order quadrature. The arb cost grows with precision and with `|z|`, as for any 1F2. Only real orders and arguments take the double kernel; a complex argument always uses arb at 53 bits and is then rounded to machine precision.
