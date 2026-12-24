---
references:
  - "A. Savitzky and M. J. E. Golay, *Smoothing and differentiation of data by simplified least squares procedures*, Anal. Chem. **36** (1964) 1627-1639."
  - "G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins University Press, 2013), §5.2 (Householder QR)."
source: src/signal/savgol.c
---
**Algorithm.** `builtin_savitzky_golay_matrix` reads the radius (an integer meaning `{r, r}`, or a list with one radius per level), the degree `n` and the derivative order `d` (a scalar or a per-level list). It checks `n + 1 <= 2r + 1` and `d <= n` (`::deg`). For each level `sg_kernel(r, n, d, 0)` computes the weights `c = V (V^T V)^-1 L`. Here `V` is the `(2r + 1) x (n + 1)` Vandermonde matrix of offsets `-r … r`, and `L` is the derivative functional at the centre (`L_m = m!/(m - d)! pos^(m - d)`). Rather than one solve per weight, it does **one** Householder QR of `V`, solves `R^T w = L`, and applies the stored reflectors in reverse to `[w; 0]`, which is `Q [w; 0]`. The centre kernel is then made exactly symmetric (even `d`) or antisymmetric (odd `d`), so a structurally zero weight is exactly `0.` rather than `1e-17` roundoff. The multidimensional result is the outer product of the per-level kernels. The 1-D kernel is in correlation order, scipy's `savgol_coeffs(..., use='dot')`.

**Data structures.** One `W x k` matrix holding the reflectors in place, the `R` diagonal kept aside, and per-level kernel arrays. The output is a fresh float64 tensor through `sig_emit(NULL, …)`: packed when large, otherwise a List of Reals.

**Complexity / limits.** `O(W k^2)` per level for the QR (`W = 2r + 1`, `k = n + 1`) plus `O(Π W_i)` for the outer product. There is no `Compile[]` lowering: the rank of the answer is fixed by a literal argument.
