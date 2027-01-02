---
source: src/special_functions/jacobi_elliptic.c
references:
  - "NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20."
---
**Algorithm.** `builtin_jacobi_am` calls `jac_builtin`. The exact rules are `am(u | 0) = u`, `am(u | 1) = 2 ArcTan[Tanh[u/2]]` and `am(0 | m) = 0`; a visible minus sign is folded by oddness.

Machine numbers go to `sf_machine_jacobi`:

- For real `u` and `0 <= m <= 1`, `jac_real` takes off whole periods `4K` (computed in double-double arithmetic), runs the arithmetic-geometric mean recurrence for the angle, and adds `2 Pi` for each period removed. That makes the result continuous.
- For a complex `u` or a real `m` outside `[0, 1]` the angle is `-i log(cn + i sn)`, moved by the multiple of `2 Pi` nearest to `Pi Re(u)/(2 Re K)`.
- For very large real `u`, where the periodic part is below rounding, the result is the linear term `Pi u/(2K)`.
- Anything else goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`.

**Data structures.** Doubles and double-double pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

**Complexity / limits.** Constant time at machine precision. `D` gives `dn` in `u`; the parameter derivative is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
