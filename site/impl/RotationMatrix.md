---
source: src/linalg/rotationmatrix.c
---
**Algorithm.** `builtin_rotationmatrix` builds the entries as expressions and evaluates them, so exact, symbolic and machine angles all work. `RotationMatrix[t]` is `rm_2d(Cos[t], Sin[t])`. `RotationMatrix[{u, v}]` calls `rm_two_vectors`, which handles 2-D and 3-D and rotates the direction of `u` onto that of `v`. `RotationMatrix[t, w]` calls `rm_axis` (3-D only, `::v3d` otherwise). `RotationMatrix[t, {u, v}]` rotates in the plane of `u` and `v`, turning `u` toward `v`. In 2-D this flips the sign of `t` when `u × v < 0`, and in 3-D it uses the axis `u × v` (`rm_cross`). Every 3-D form is Rodrigues' formula with the axis left unnormalised: `R = c I + (s/|w|) [w]× + ((1 − c)/w.w) w wᵀ`. For a vector pair, `c = u.v/N`, `s/|w| = 1/N` and `N = Sqrt[(u.u)(v.v)]`, so rational input gives a rational matrix without an unnecessary radical. Anti-parallel 3-D vectors give `::spln`, and a list that is neither a scalar nor a vector pair gives `::inpf`.

**Data structures.** Small helper constructors (`rm_add`, `rm_mul`, `rm_pow`, `rm_div`, `rm_sqrt`, `rm_dot`) build `Expr` trees, and `rm_3d` assembles the nine entries.

**Complexity / limits.** Constant work. Only 2-D and 3-D rotations are supported, and `n`-D input stays unevaluated. A symbolic axis is assumed real, with no `Conjugate`. There is no numeric fast path or `Compile[]` lowering, because the result is a small matrix rather than an element-wise map. This is listed as a deliberate exemption.
