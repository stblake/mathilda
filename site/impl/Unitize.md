---
source:
  - src/piecewise.c
  - src/ndkernels.c
  - src/compile/compile_emit_mathfn.c
---
**Algorithm.** `builtin_unitize` (`src/piecewise.c`) always answers with the exact Integer `0` or `1`.

- **One argument.** A machine Integer or Real goes straight to `unitize_machine_i` / `unitize_machine_r` (`x != 0`, so `-0.` is zero, and a NaN declines). Every other argument is classified by `unitize_zero_class`:
  - Any infinity is non-zero.
  - An exact or MPFR real is decided by its sign (`ustep_real_sign`).
  - A `Complex` is zero only when both parts are.
  - A closed-form numeric quantity such as `Sin[1]^2 + Cos[1]^2 - 1` goes to `zero_test_decide`, the exact-or-certified zero test that `Equal` uses.
  - An undecided case is left unevaluated.
- **Two arguments.** `unitize_threshold_class` first requires a certified positive real `dx` and issues `Unitize::post` for a non-positive one. Two machine numbers then use `unitize_machine_tol_i` / `_tol_r`. The integer form tests `x >= dx || x <= -dx`, so `-2^63` cannot overflow an `Abs`. Anything else evaluates `Abs[x] - dx` and reads its certified sign with `ustep_class`, falling back to the zero test for a tie (`Abs[x] == dx` gives `1`).

**Data structures.** The four `unitize_machine_*` helpers are both the scalar machine path and the narrowing buffer kernels `NDKU_Unitize` (real to int64, int64 to int64) and `NDKB_Unitize` (a broadcast threshold) in `src/ndkernels.c`. `Unitize` is on `INT64_OK` in `src/pack.c`, so a packed float64 or int64 buffer maps to a packed int64 buffer. A `SparseArray` threads its value buffer through the same kernel. `Compile[]` lowers `Unitize[x]` as `x != 0` (the modulus for a complex `x`) and `Unitize[x, dx]` as `Abs[x] >= dx` (`src/compile/compile_emit_mathfn.c`). A run-time threshold `<= 0` hands the call back to the interpreter.

**Complexity / limits.** One comparison per machine element. Exact symbolic constants cost one zero test, which may need certified numerics. An int64 buffer with a Real threshold, a complex buffer, a NaN, or a non-positive threshold declines the buffer path, and the element-wise List path answers.
