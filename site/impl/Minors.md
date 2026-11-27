---
source: src/linalg/minors.c
---
**Algorithm.** `builtin_minors` → `minors_run` parses `Minors[m]` (`k = min(rows, cols) - 1`), `Minors[m, k]` or `Minors[m, k, f]`. `mn_subsets` enumerates the k-subsets of the row indices and of the column indices in lexicographic order, using a C(n, k) counter from `mn_binom`. Entry `(r, c)` of the result is `Det` (or `f`) of the submatrix built from the r-th row subset and the c-th column subset. Machine input without `f` goes to `minors_machine`, which runs one partial-pivot LU determinant (`mn_det`) per submatrix on raw doubles, real or complex. Exact, symbolic, MPFR input, or any call with `f`, goes to `minors_generic`. That function builds each submatrix with `mn_sub` and evaluates `Det[sub]` or `f[sub]`. `k = 0` gives `{{1}}`; `k < 0` or `k > min(rows, cols)` gives `{}`.

**Data structures.** Subsets are a flat `int` array of `count * k` indices. The machine path loads the matrix once into a row-major `double` buffer (`mn_load`), copies each `k x k` block into a scratch buffer and returns a packed `C(r,k) x C(c,k)` matrix. `la_minors_machine` is the one helper behind List, packed, `NDArray` and `Compile[]`.

**Complexity / limits.** `C(r,k) C(c,k)` determinants of cost `O(k^3)` each. The full `(n-1)`-minor matrix of an `n x n` matrix therefore costs `O(n^5)`. The output size grows combinatorially in `k`, so large mid-range `k` is limited by memory. The subset counter saturates instead of overflowing.
