# ChineseRemainder

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ChineseRemainder[{r1, r2, ...}, {m1, m2, ...}]`**

the smallest x \>= 0 with x == ri (mod mi) for all i; 0 \<= x \< LCM\[m1, m2, ...\].

**`ChineseRemainder[{r1, r2, ...}, {m1, m2, ...}, d]`**

the smallest such x \>= d. The moduli need not be pairwise coprime: a solution exists iff each pair of congruences agrees modulo the gcd of their moduli; an inconsistent system stays unevaluated. Exact via GMP for arbitrary-precision residues and moduli. Lists that are not equal-length integers with positive moduli draw ChineseRemainder::pilist; a non-integer d draws ChineseRemainder::int.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= ChineseRemainder[{3, 4}, {4, 5}]
Out[1]= 19

In[2]:= ChineseRemainder[{2, 3, 5}, {3, 5, 7}]
Out[2]= 68

In[3]:= ChineseRemainder[{2, 3, 5}, {3, 5, 7}, 100]
Out[3]= 173

In[4]:= ChineseRemainder[{1, 2}, {6, 10}]
Out[4]= ChineseRemainder[{1, 2}, {6, 10}]

In[5]:= Mod[ChineseRemainder[{123, 456, 789}, {1000000007, 1000000009, 1000000021}], {1000000007, 1000000009, 1000000021}]
Out[5]= {123, 456, 789}
```

### Applications (6)

```mathematica
In[6]:= ChineseRemainder[{2, 3}, {3, 5}]
Out[6]= 8

In[7]:= ChineseRemainder[{1, 2, 3}, {2, 3, 5}]
Out[7]= 23

In[8]:= ChineseRemainder[{3, 4}, {5, 7}, 2]
Out[8]= 18

In[9]:= ChineseRemainder[{2, 8}, {6, 10}]
Out[9]= 8

In[10]:= ChineseRemainder[{1, 2}, {6, 10}]
Out[10]= ChineseRemainder[{1, 2}, {6, 10}]

In[11]:= ChineseRemainder[{123, 456}, {10^9 + 7, 10^9 + 9}]
Out[11]= 499999841499998989
```

## Implementation notes

**Algorithm.** `builtin_chineseremainder` reconstructs the integer `x` from a list of
residues `{r1, ..., rk}` and moduli `{m1, ..., mk}` by a **streaming
extended-Euclidean CRT fold**. It carries a running pair `(x, M)` -- the current
solution and the LCM of the moduli seen so far -- initialised from the first
congruence, and folds in each subsequent `(ri, mi)` in turn.

*The fold step.* To merge `x ≡ a (mod M)` with `x ≡ ri (mod mi)`, it runs the extended
Euclidean algorithm on `M` and `mi` to obtain `g = GCD[M, mi]` and Bezout cofactors.
The merged congruence is solvable iff `g` divides `ri - a`; if it does not, the system
is inconsistent and the builtin returns `NULL`, leaving the `ChineseRemainder[...]`
surface unevaluated. When it is solvable, the update sets the new modulus to
`LCM[M, mi] = M*mi/g` and lifts `x` to the unique residue modulo that LCM. Handling the
general `g > 1` case here is exactly what lets the moduli be non-coprime.

*Range normalisation.* The final `x` is reduced into `0 <= x < M` (or, given the
optional offset `d`, into `d <= x < d + M` by adding the appropriate multiple of `M`).

**Data structures.** All arithmetic is on `mpz_t` GMP integers, so residues and moduli
of arbitrary size are exact; results are normalised back to `EXPR_INTEGER` /
`EXPR_BIGINT` via `expr_bigint_normalize`. Inputs are validated to be two equal-length
lists of integer-like values (plus an optional integer offset) before the fold begins.

**Complexity.** Linear in the number of congruences, each fold step costing one extended
GCD -- `O(k * M(n) log n)` for `k` congruences of `n`-bit moduli, dominated by GMP's
sub-quadratic GCD. No factorisation of the moduli is required.

- Integer-only; machine integers and GMP bigints share one path, so a residue-number-system recovery over large coprime moduli returns the full bignum (`ChineseRemainder[data, keys]` with prime keys is the CRT-encryption idiom).
- The moduli need **not** be pairwise coprime: a solution exists iff every pair of congruences agrees modulo the gcd of their moduli. When the system is inconsistent, `ChineseRemainder` is left unevaluated, e.g. `ChineseRemainder[{1, 2}, {6, 10}]` (since `1 ≢ 2 (mod gcd(6, 10) = 2)`).
- Computed by a streaming pairwise CRT fold: an accumulator congruence `x ≡ x_acc (mod m_acc)` is merged with each `(ri, |mi|)` via `mpz_gcdext` (`x_acc += ((ri − x_acc)/g)·u·m_acc`, `m_acc = lcm`), reducing modulo the running lcm each step. The final `x = d + ((x_acc − d) mod L)` gives the smallest `x ≥ d` and handles a negative `d` and empty lists (`L = 1`).
- If all `0 ≤ ri < mi` the result satisfies `x mod mi == ri`; unreduced or negative residues are handled (the result gives `x mod mi == ri mod mi`).
- Edge cases and messages (as in the reference):
  - Two lists of numbers that are not equal-length integers with **positive** moduli draw `ChineseRemainder::pilist`. That covers a zero or negative modulus, a length mismatch, and a rational, real or complex entry. Symbolic entries leave the call unevaluated silently.
  - A non-integer offset `d` draws `ChineseRemainder::int`.
  - Empty lists stay unevaluated. They used to give `0`; the reference itself gives `ChineseRemainder[{}, {}, 5]` an `argrx` message, which Mathilda does not copy.
  - A wrong argument count draws `ChineseRemainder::argr` (one argument) or `::argrx`, with the reference's "2 arguments are expected" wording.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/)

- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", §4.3.2 (modular arithmetic and the CRT).
- Ding, Pei & Salomaa, "Chinese Remainder Theorem: Applications in Computing, Coding, Cryptography" (1996).
- von zur Gathen & Gerhard, "Modern Computer Algebra", §5.4 (the extended Euclidean algorithm and CRT).
- von zur Gathen & Gerhard, "Modern Computer Algebra", §5.4.
- Source: [`src/numbertheory/chineseremainder.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/chineseremainder.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_chinese_remainder.c`](https://github.com/stblake/mathilda/blob/main/tests/test_chinese_remainder.c)
- Tests: [`tests/test_divisibility_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_divisibility_review.c)
- Tests: [`tests/test_linkedlist_numeric.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_numeric.c)

## Notes & additional examples

### Notes

`ChineseRemainder[{r1, ..., rk}, {m1, ..., mk}]` inverts the residue map: it recovers
the unique `x` in `0 <= x < LCM[m1, ..., mk]` whose remainder modulo each `mi` is `ri`.
This is the constructive Chinese Remainder Theorem, and it is what makes a *residue
number system* usable -- a large integer can be carried as its residues against several
moduli, added and multiplied component-wise in parallel, and reassembled by
`ChineseRemainder` at the end.

Unlike the textbook statement, the implementation does not require the moduli to be
pairwise coprime. A solution to a pair of congruences `x ≡ ri (mod mi)` and
`x ≡ rj (mod mj)` exists if and only if `ri ≡ rj (mod GCD[mi, mj])`; when that holds
for every pair the congruences fuse into one modulo `LCM`, and when it fails the system
has no solution and the call is returned unevaluated. The optional offset `d` reports
the least solution at or above `d`, in `d <= x < d + LCM`, which is convenient when the
natural representative is wanted in a particular range.
