---
source: src/linalg/permanent.c
references:
  - "H. J. Ryser, *Combinatorial Mathematics* (1963)."
  - "D. G. Glynn, *The permanent of a square matrix*, European J. Combin. **31** (2010) 1887-1891."
  - "L. G. Valiant, *The complexity of computing the permanent*, Theoret. Comput. Sci. **8** (1979) 189-201."
---
**Algorithm.** `builtin_permanent` reads the options in `perm_parse_opts`, and `perm_plan` selects one of four algorithms: expansion along rows with a table of column sets, the same computation from the bottom up (`"MixedCoefficient"`), Ryser's formula, and Glynn's formula. The last two visit their terms in Gray code order, so that each step updates the `n` row sums by one column. The automatic choice is the expansion for `n <= 3` and for symbolic matrices, and a Gray code method for dense numeric ones. For a matrix less than half full the bottom-up method runs first, with a limit on its work.

The arithmetic is chosen by the entries:

- machine numbers use doubles; a result that overflows is recomputed as an arbitrary-precision number;
- arbitrary-precision numbers use guard bits;
- exact rationals are scaled to integers and computed modulo several word-size primes, then combined by the Chinese remainder theorem;
- symbolic polynomials use FLINT polynomials, and other entries the evaluator.

With `Modulus -> m` the algorithm runs directly in residues when `m < 2^50`; otherwise the exact value is reduced.

**Data structures.** Hash tables keyed by bit sets of columns; flat arrays of numbers for the Gray code loops.

**Complexity / limits.** About `n 2^n` operations for a dense matrix, with Glynn's formula half of that. Beyond size 62 only the column-set methods apply, so a large matrix must be sparse. Attribute: `Protected`.
