---
source:
  - src/linalg/kronecker.c
  - src/sparse/sparse_struct.c
---
**Algorithm.** `builtin_kroneckerproduct` requires at least two arguments (`::argm` / `::argmu`). It validates every operand with `kp_read` before computing anything. A symbolic operand leaves the call unevaluated silently, a ragged one gives `::rect`, and with three or more arguments every operand but the last must have rank ≤ 2. The product then folds from the left through `kp_pair`. `kp_layout` treats the result as a regrouping of the tensor product `T` and computes one stride per T-index. Two vectors give the outer product. A matrix followed by a vector treats the vector as a row. Otherwise result axis `j` joins T-index `j` with T-index `h + j`, `h = floor(R/2)`, which gives the `(m p) x (n q)` block matrix for two matrices. `kp_fill` writes each entry `a_i * b_j` as one multiply and store. Two exact-integer operands multiply in `int64` (`ci_mul_i64`) and fall back to the exact boxed path `kp_boxed` on overflow. A machine number on either side makes the whole result machine. Symbols or Rationals give evaluated `Times[a_i, b_j]`. A SparseArray argument is handled first by the native sparse kernel `nat_kronecker`.

**Data structures.** Leaves are classified into the bit set `KL_INT | KL_REAL | KL_CPLX_M | …` (`leaf_kind`, `nd_kind`). Index offsets per operand come from `kp_offsets`. A buffer result inherits the presentation of an array operand, and two plain Lists give a fresh packed result.

**Complexity / limits.** `Π size` entries, computed in one pass. The rank of each operand is limited to `KP_MAX_RANK = 64`. `Compile[]` lowers the machine case (`R2_KRON`).
