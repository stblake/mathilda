---
references:
  - "M. Unser, A. Aldroubi and M. Eden, *On the asymptotic convergence of B-spline wavelets to Gabor functions*, IEEE Trans. Inform. Theory **38** (1992) 864-872."
  - "M. Unser, *Splines: a perfect fit for signal and image processing*, IEEE Signal Process. Mag. **16** (1999) 22-38."
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source:
  - src/signal/spline.c
  - src/signal/signal_init.c
---
**Algorithm.** `builtin_gaussian_spline` (`src/signal/spline.c`) evaluates the normal density whose variance `(n + 1)/12` equals that of the centred B-spline of degree `n`, scipy's `gauss_spline`. When either argument is a machine real, it reads both with `sig_scalar_real`, requires `n > -1`, and calls the helper `gauss_spline(x, n) = exp(-x^2/(2 s2))/sqrt(2 pi s2)`, `s2 = (n + 1)/12`. Otherwise both must be exact or arbitrary-precision reals with `n > -1`, and it evaluates the closed form `Sqrt[6/((n + 1) Pi)] Exp[-6 x^2/(n + 1)]`, so `GaussianSpline[0, 3]` is `Sqrt[3/(2 Pi)]`. Symbolic or complex arguments return `NULL` (unevaluated).

**Data structures.** The binary kernel `GS_KERNEL` (`gs_kernel`: declines a complex element or `n <= -1`, else calls `gauss_spline`; `real_closed`) is registered by `sig_spline_init` with `symtab_set_ndarray_binary_kernel`. The head is `Listable | NumericFunction` (set by `sig_setup` in `signal_init.c`), so a packed list or `NDArray` of points, or of orders, threads through the kernel on the raw buffer. Through the kernel registry the same helper is the `Compile[]` lowering at scalar and array shapes, so scalar, packed, `NDArray` and compiled values agree bit for bit. A real-only row in `compile_mgd_special.c` lowers it at `WorkingPrecision -> n`.

**Complexity / limits.** One `exp` and one `sqrt` per point, `O(len)` over a buffer. It is an approximation: the cubic B-spline is `2/3` at `0`, `GaussianSpline[0, 3]` is `0.691`; the error shrinks as `n` grows. For exact B-spline interpolation use the spline filters `SplineFilterCoefficients` and `SplineFilterEvaluate`.
