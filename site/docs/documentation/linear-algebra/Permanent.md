# Permanent

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Permanent[m]`**

gives the permanent of the square matrix m: the sum over all permutations sigma of Product\[m\[\[i, sigma\[i\]\]\], {i, n}\].

**`Permanent[m, Modulus -> n]`**

computes the permanent modulo n.

<details>
<summary>Notes</summary>

Method -\> "MemoizedExpansion" (row expansion memoised on the used column set; zero entries prune), "MixedCoefficient" (coefficient of x1...xn in Prod\_i Sum\_j m\[\[i,j\]\] xj, a layered DP), "Ryser" (Gray-code inclusion- exclusion, O(n 2^n)) or "Glynn" (Gray-code sign vectors, O(n 2^(n-1))). Automatic uses MemoizedExpansion for symbolic, small or sparse matrices and Glynn otherwise (Ryser modulo an even n). Exact matrices are computed multi-modularly (50-bit primes + CRT); machine matrices in doubles (an overflow gives an MPFR result); MPFR matrices at their own precision; symbolic matrices give the expanded polynomial.

</details>

## Examples (19)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Permanent[{{a, b}, {c, d}}]
Out[1]= b c + a d

In[2]:= Permanent[{{7, 3, 1}, {9, 51, 11}, {1, 38, 0}}]
Out[2]= 3352

In[3]:= Permanent[HilbertMatrix[5]]
Out[3]= 32104903/470400000

In[4]:= Permanent[N[HilbertMatrix[5], 40]]
Out[4]= 0.06825021896258503401360544217687074829932
```

Derangements

```mathematica
In[5]:= Table[Permanent[ConstantArray[1, {n, n}] - IdentityMatrix[n]], {n, 10}]
Out[5]= {0, 1, 2, 9, 44, 265, 1854, 14833, 133496, 1334961}
```

```mathematica
In[6]:= Table[RootReduce[Permanent[Table[Exp[2 Pi I (j - 1) (k - 1)/n], {j, n}, {k, n}]]], {n, 3, 11, 2}]
Out[6]= {-3, -5, -105, 81, 6765}
```

### Options (1)

```mathematica
In[7]:= m = RandomInteger[46, {18, 18}]; Permanent[m, Modulus -> 47] === Mod[Permanent[m], 47]
Out[7]= True
```

### Applications (12)

Like a determinant without the minus signs

```mathematica
In[8]:= Permanent[{{a, b}, {c, d}}]
Out[8]= b c + a d
```

```mathematica
In[9]:= Permanent[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}]
Out[9]= 463

In[10]:= Permanent[{{1.5, 2}, {0.5, 1}}]
Out[10]= 2.5

In[11]:= Permanent[ConstantArray[1, {6, 6}]] == 6!
Out[11]= True
```

Permutations of 6 objects without a fixed point

```mathematica
In[12]:= Permanent[Table[If[i == j, 0, 1], {i, 6}, {j, 6}]]
Out[12]= 265
```

Ways to assign four people to jobs they can do

```mathematica
In[13]:= Permanent[{{1, 1, 0, 0}, {1, 1, 1, 0}, {0, 1, 1, 1}, {0, 0, 1, 1}}]
Out[13]= 5
```

Band matrices of ones give Fibonacci numbers

```mathematica
In[14]:= Table[Permanent[Table[If[Abs[i - j] <= 1, 1, 0], {i, n}, {j, n}]], {n, 1, 8}]
Out[14]= {1, 2, 3, 5, 8, 13, 21, 34}
```

```mathematica
In[15]:= Permanent[{{1/2, 1/3}, {1/4, 1/5}}]
Out[15]= 11/60
```

10 mod 7

```mathematica
In[16]:= Permanent[{{1, 2}, {3, 4}}, Modulus -> 7]
Out[16]= 3
```

The method does not change an exact result

```mathematica
In[17]:= Table[Permanent[{{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}, Method -> m], {m, {"Glynn", "Ryser", "MixedCoefficient", "MemoizedExpansion"}}]
Out[17]= {463, 463, 463, 463}
```

```mathematica
In[18]:= Permanent[{{x, 1}, {1, x}}, Method -> "MemoizedExpansion"]
Out[18]= 1 + x^2
```

A sparse matrix may be large

```mathematica
In[19]:= Permanent[IdentityMatrix[100]]
Out[19]= 1
```

## Algorithm

permanent.c - Permanent[m], Permanent[m, Modulus -> p], Method -> ...

```text
  perm(m) = Sum over sigma in S_n of Prod_i m[[i, sigma(i)]]
```

Unlike the determinant there is no polynomial-time algorithm (computing the permanent is #P-hard, Valiant 1979), so the work is choosing the right exponential algorithm and running it in the cheapest arithmetic.

ALGORITHMS (Method -> ...)

```text
  "MemoizedExpansion"  top-down expansion along the rows, memoised on the
                       set of columns already used: O(n 2^n) dense, but a
                       zero entry prunes its whole subtree, so a sparse
                       matrix costs only its reachable column sets.  No
                       subtraction: exact symbolic answers, no cancellation.
  "MixedCoefficient"   perm(m) is the coefficient of x1 x2 ... xn in
                       Prod_i (Sum_j m[[i,j]] x_j); computed bottom-up one
                       row (factor) at a time, keeping only square-free
                       monomials -- a layered DP over column sets.
  "Ryser"              Ryser's inclusion-exclusion formula (1963), Gray-code
                       ordered so each step updates the n row sums by one
                       column: O(n 2^n).
  "Glynn"              Glynn's formula (2010), a Gray code over the sign
                       vectors delta in {+-1}^(n-1): O(n 2^(n-1)), half of
                       Ryser.  Divides by 2^(n-1), so not over Z/p, p even.
  Automatic            the cascade below.
```

ARITHMETIC FAMILIES (chosen from the entries)

```text
  machine real         hand-specialised double kernels; the same function
                       serves the plain List, the packed List, the visible
                       NDArray and Compile[] (ndla_permanent), so all four
                       surfaces agree bit for bit.  An overflowing result is
                       recomputed as a 53-bit MPFR (never inf/nan).
  machine complex      double re/im ring.
  MPFR real / complex  at the input precision plus guard bits, rounded back.
  exact rational       rows scaled to integers, then multi-modular: the
                       method runs in Z/p for word primes p < 2^31 and the
                       residues are combined by CRT (GMP), with the number
                       of primes fixed in advance by |perm| <= Prod_i
                       Sum_j |m[[i,j]]|.
  Modulus -> p         the method in Z/p directly (p < 2^50); a larger p
                       computes the exact value and reduces it.
  symbolic             polynomial entries: FLINT fmpq_mpoly over the atoms;
                       otherwise Expr arithmetic through the evaluator; the
                       result is expanded (unless an entry has a sum in a
                       denominator).
```

### The Automatic Cascade

```text
  n <= 3 or symbolic          MemoizedExpansion (no cancellation)
  sparse (< half nonzero)     MixedCoefficient run speculatively under a
                              transition budget (Gray steps / 512, floor
                              2^16) and a 2^24-set layer cap; if it runs
                              over, the Gray method below
  dense, or over budget       Glynn; Ryser in Z/p for even p
  n > 62                      MixedCoefficient (no Gray walk can finish)

  symbolic polynomial entries run in FLINT fmpq_mpoly over their atoms and
  come back in canonical order, stamped (no evaluator pass when the atoms
  are plain); algebraic constants run in a number field.
```

Every kernel polls the TimeConstrained/interrupt deadline and unwinds cleanly (everything freed, the builtin declines, the evaluator aborts).

Memory (SPEC section 4): the call is borrowed; results are fresh.

## Implementation notes

**Algorithm.** `builtin_permanent` reads the options in `perm_parse_opts`, and `perm_plan` selects one of four algorithms: expansion along rows with a table of column sets, the same computation from the bottom up (`"MixedCoefficient"`), Ryser's formula, and Glynn's formula. The last two visit their terms in Gray code order, so that each step updates the `n` row sums by one column. The automatic choice is the expansion for `n <= 3` and for symbolic matrices, and a Gray code method for dense numeric ones. For a matrix less than half full the bottom-up method runs first, with a limit on its work.

The arithmetic is chosen by the entries:

- machine numbers use doubles; a result that overflows is recomputed as an arbitrary-precision number;
- arbitrary-precision numbers use guard bits;
- exact rationals are scaled to integers and computed modulo several word-size primes, then combined by the Chinese remainder theorem;
- symbolic polynomials use FLINT polynomials, and other entries the evaluator.

With `Modulus -> m` the algorithm runs directly in residues when `m < 2^50`; otherwise the exact value is reduced.

**Data structures.** Hash tables keyed by bit sets of columns; flat arrays of numbers for the Gray code loops.

**Complexity / limits.** About `n 2^n` operations for a dense matrix, with Glynn's formula half of that. Beyond size 62 only the column-set methods apply, so a large matrix must be sparse. Attribute: `Protected`.

- `Protected`. `Permanent::matsq` for anything that is not a non-empty square matrix, `Permanent::argx` for a wrong argument count, `Permanent::bdmtd` for an unknown `Method`, `Permanent::modp` for a bad `Modulus`, and `Permanent::optx` for an unknown option.
- **The four methods.** Each is written once, against a small ring interface, and runs in every arithmetic family below.
  - `"MemoizedExpansion"` expands along the rows and memoises each partial permanent by the set of columns already used. A zero entry prunes its whole subtree, so a dense matrix costs n·2ⁿ and a sparse one only its reachable column sets. Column sets are multiword bitsets, so there is no size cap: a tridiagonal 80×80 is instant.
  - `"MixedCoefficient"` computes the coefficient of x₁⋯xₙ in Πᵢ(Σⱼ mᵢⱼ xⱼ), multiplying in one factor at a time and dropping every monomial with a repeated variable. This is a layered DP over column sets.
  - `"Ryser"` is Ryser's inclusion–exclusion formula, walked in Gray-code order, so each step updates the n row sums by one column: O(n·2ⁿ).
  - `"Glynn"` is Glynn's formula over sign vectors δ ∈ {±1}ⁿ⁻¹, also in Gray-code order: O(n·2ⁿ⁻¹). It divides by 2ⁿ⁻¹, so it runs as Ryser modulo an even `n`.
- **The Automatic cascade** (v0.6989).
  - Symbolic matrices and n ≤ 3 use MemoizedExpansion, which needs no subtraction, so there is no cancellation.
  - A dense matrix (half or more of its entries nonzero) goes straight to Glynn (Ryser modulo an even `n`). Its middle layer has ~C(n, n/2) column sets.
  - Any other matrix runs the layered `"MixedCoefficient"` DP *speculatively*, under a transition budget and a cap of 2²⁴ sets per layer. If the DP finishes, that is the answer at no extra cost. If it runs over, Glynn (or Ryser) runs, and at most the budget was spent.
  - The budget is the Gray walk's steps (n·2ⁿ⁻¹, or n·2ⁿ for Ryser) ÷ 512, since a DP transition (a hash insert and a multiply-add on one thread) costs about 512 threaded Gray operations. It has a floor of 2¹⁶ transitions (~3 ms), because at small n the walk is far from its threaded speed.
  - This replaced an a-priori estimate (min(C(n, r), Π nnzᵢ)) that was loose by orders of magnitude: Automatic took 52.9 s on a pentadiagonal 30×30 that the DP does in 1 ms, and ran out of memory at 300×300. A separate probe of the zero pattern, tried in between, cost up to half of the DP it was predicting.
  - The Gray-code methods enumerate 2ⁿ subsets, so above n = 62 the DP is used.
- **Row order** (v0.6989). The column-set methods process the rows greedily: next comes the row that brings the fewest columns not yet touched (ties: fewest nonzeros). A banded matrix stays in band order, with one new column per row and sets O(bandwidth) wide. The earlier sort by nonzero count moved the short edge rows to the front.
- **Arithmetic families.**
  - *Machine real:* hand-specialised `double` Gray-code kernels. The plain List, packed List, visible `NDArray` and `Compile[]` (`ND_REDS`, `CompileDiagnostics` reports `Compiled -> True`) all run the one function, so they agree bit for bit. A result outside the normal double range is recomputed as a 53-bit MPFR value, never `inf`: `Permanent[1. {{10^200, 1}, {1, 10^200}}]` is `1.*^400`.
  - *Machine complex*, and *MPFR real/complex:* MPFR runs at the input precision plus guard bits (n + 16 for the subtractive methods) and rounds the result back. `Permanent[N[HilbertMatrix[10], 40]]` is `0.001258656995104424682846147525760662111784` with every method.
  - *Exact integer/rational:* each row is scaled to integers. Glynn and Ryser then run modulo word primes below 2⁵⁰ and the results are combined by CRT. The number of primes is fixed by |perm| ≤ Πᵢ Σⱼ |mᵢⱼ|. The memo methods run once in GMP integers. The result is divided by the row scalings at the end.
  - *`Modulus -> p`:* the method runs in Z/p for p < 2⁵⁰, with rational entries reduced when their denominators are invertible. A larger modulus, or entries Z/p cannot hold, takes the exact permanent and reduces it (`Mod`, or `PolynomialMod` for symbolic entries).
  - *Algebraic entries* (roots of unity, radicals, `I`, `Root` objects): exact `nf_elem` arithmetic in the number field their atoms generate, via `flint_qqbar_alg_apply`. The permanent of the 13×13 unit Fourier matrix, a sum of 13! terms, takes 0.05 s.
  - *Symbolic, polynomial entries* (v0.6989): FLINT `fmpq_mpoly` arithmetic in the entries' *atoms*. An atom is any subexpression that is not a rational number, `Plus`, `Times`, or a positive integer power: a symbol, `Subscript[a, 1, 2]`, `Sin[x]`, `Sqrt[y]`.
    - The result is rendered back and evaluated once, so the evaluator still decides relations among atoms (`Sqrt[y]^2` becomes `y`).
    - Fast case: `Plus`, `Times` and `Power` carry only their builtins, and every atom is a symbol or a call of a head with no builtin, values or UpValues. Then the sum is built directly in canonical order and stamped as a fixed point (`eval_mark_fixed_point`), with no evaluator pass. Multilinear terms of one length are ordered by an LSD radix sort on atom ids, reverse-lexicographic, the order `Plus` gives them. Anything else is sorted with `expr_compare`.
    - Every result is `SameQ` to `Expand` of the permutation-sum definition, term order included.
    - The generic 8×8 (40320 terms) went from 0.84 s to 0.019 s, against Maxima's 0.017 s. The permanental polynomial of a 16-vertex graph went from 2.0 s to 0.02 s.
  - *Symbolic, other entries* (a sum in a denominator, an inexact or complex number among symbols): `Expr` arithmetic, keeping products expanded as they form. The memo methods share subresults, so a nested value would expand to exponentially many terms at the end. The answer is the expanded polynomial, unless an entry has a sum in a denominator. `SparseArray` input is read as `Normal[s]`.
- **Machine accuracy** (v0.6989).
  - The machine kernels rebuild their running sums from the Gray state every 1024 steps, so rounding does not ride along the walk, and they sum terms with Neumaier compensation.
  - What remains is each formula's own cancellation. Glynn's relative error on [0, 1) entries is ~10⁻¹⁵ at n = 10 and ~6·10⁻¹³ at n = 22. Ryser's is far worse: 10⁻⁸ at n = 18 and 4·10⁻⁶ at n = 22, so only Glynn is ever chosen automatically.
  - `"MixedCoefficient"` subtracts nothing, so it is exact to rounding on a nonnegative matrix.
  - Machine complex matrices have a dedicated interleaved re/im kernel. It was about 10× the real kernel through the generic ring, and is ~2.5× now.
- **Timeouts** (v0.6989). The evaluator-free kernels run as an AbortProtect region (`abort_protect_push`), polling the deadline themselves. Rings whose operations can be long (polynomial, number field, GMP, `Expr`) poll after every operation. `TimeConstrained`'s asynchronous backstop therefore never unwinds through them. A symbolic 30×30 under `TimeConstrained[…, 0.3]` had leaked 388 MB per timeout; it now stops within ~0.1 s of the deadline with nothing leaked (`leaks --atExit`: 0).
- **Parallel and bit-stable.** The Gray-code walks are cut into 64 fixed blocks. Each block starts from `gray(k)` computed directly, the blocks run on worker threads (`mp_parallel_for`) for the machine, Z/p and MPFR families, and the partial sums are added in block order. The answer is therefore the same bits whatever the thread count. Products are formed as four interleaved chains for instruction-level parallelism. Z/p multiplication estimates the quotient in doubles (`mp_mulmod`), with no hardware division.
- Every kernel polls the `TimeConstrained` / interrupt deadline and unwinds with everything freed.

**Attributes:** `Protected`.

## References

**See also:** [Automatic](../../expression-information/Automatic/), [Protected](../../expression-information/Protected/), [Method](../../expression-information/Method/), [Modulus](../../algebra/Modulus/), [NDArray](../../linear-algebra/NDArray/), [CompileDiagnostics](../../control-flow/CompileDiagnostics/), [Mod](../../arithmetic/Mod/), [PolynomialMod](../../algebra/PolynomialMod/)

- H. J. Ryser, *Combinatorial Mathematics* (1963).
- D. G. Glynn, *The permanent of a square matrix*, European J. Combin. **31** (2010) 1887-1891.
- L. G. Valiant, *The complexity of computing the permanent*, Theoret. Comput. Sci. **8** (1979) 189-201.
- Source: [`src/linalg/permanent.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/permanent.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_permanent.c`](https://github.com/stblake/mathilda/blob/main/tests/test_permanent.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | the algorithm, see below |
| `Modulus` | `0` | with an integer `m >= 2`, the result modulo `m`; `0` means no reduction |

The values of `Method`:

- `Automatic` uses `"MemoizedExpansion"` for symbolic entries and up to size 3. A dense numeric matrix uses `"Glynn"`, or `"Ryser"` for an even modulus. A matrix with fewer than half of its entries nonzero tries `"MixedCoefficient"` first and falls back when that grows too large.
- `"MemoizedExpansion"` expands along the rows and remembers the value for each set of columns. Good for symbolic and sparse matrices; no subtractions.
- `"MixedCoefficient"` builds up the products row by row, one value for each set of columns used. Good for sparse and band matrices.
- `"Ryser"` is inclusion and exclusion over the sets of columns.
- `"Glynn"` is a sum over vectors of signs, with half as many terms as `"Ryser"`. It divides by a power of 2, so `"Ryser"` takes its place for an even modulus.

### Notes

- The permanent is the sum over all permutations `p` of the products `m[[1, p(1)]] ... m[[n, p(n)]]`. Unlike `Det` it has no fast algorithm: the work about doubles with each row of a dense matrix.
- The permanent of a 0-1 matrix counts the perfect matchings of a bipartite graph.
- A matrix that is not square gives the message `Permanent::matsq`.
- See also `Det`, `Minors`, `Permutations`.
