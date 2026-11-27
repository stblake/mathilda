---
source: src/special_functions/surd.c
---
**Algorithm.** `builtin_cuberoot` is `Surd[x, 3]` under its own name. A machine real `x` goes straight to `sf_cuberoot_r`, which is `sf_surd_r(x, 3)`, that is, libm `cbrt` on `|x|` with the sign restored. That kernel is registered as `CubeRoot`'s own unary NDArray, packed and `Compile[]` kernel. A non-real number (`Complex`, or a numeric quantity whose sign is non-real) emits `CubeRoot::preal` and stays unevaluated. Everything else re-evaluates as `Surd[x, 3]`. An exact perfect cube becomes an integer, a negative non-cube becomes `-Power[-x, 1/3]`, and a symbolic `x` becomes `Surd[x, 3]`.

**Data structures.** `double` on the machine path, and `Expr` trees otherwise.

**Complexity / limits.** `O(1)`. The result is always the real cube root, so it differs from `x^(1/3)`, which is the principal complex root for negative `x`.
