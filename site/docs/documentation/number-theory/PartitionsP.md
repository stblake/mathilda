# PartitionsP

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PartitionsP[n]`**

the number p(n) of unrestricted partitions of the integer n: p(0) = 1, p(n) = 0 for n \< 0, PartitionsP\[100\] is 190569292. Exact for any machine-integer n, by a table below 1000 and the Hardy-Ramanujan-Rademacher series above.

**`IntegerPartitions[n]`**

lists the partitions themselves.

<details>
<summary>Notes</summary>

Listable; a packed integer list and Compile answer from the same int64 table while p(n) fits (n \<= 405). A non-integer or symbolic n stays unevaluated; the wrong number of arguments draws PartitionsP::argx.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Table[PartitionsP[k], {k, 0, 12}]
Out[1]= {1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42, 56, 77}

In[2]:= PartitionsP[100]
Out[2]= 190569292

In[3]:= PartitionsP[4096]
Out[3]= 6927233917602120527467409170319882882996950147283323368445315320451
```

### Worked examples (1)

```mathematica
In[4]:= PartitionsP[{2, 4, 6}]
Out[4]= {2, 5, 11}
```

### Applications (3)

```mathematica
In[5]:= PartitionsP[10]
Out[5]= 42

In[6]:= PartitionsP[100]
Out[6]= 190569292

In[7]:= Table[Mod[PartitionsP[5 k + 4], 5], {k, 0, 5}]
Out[7]= {0, 0, 0, 0, 0, 0}
```

## Options & behaviour

**Large n (review 2, F11/H6).** Past the table, `p(n)` is FLINT's Hardy-Ramanujan-Rademacher
evaluation (`partitions_fmpz_ui`) when FLINT is linked: `PartitionsP[10^10]` takes about a
second and `PartitionsP[10^11]` a few, where the previous engine ran past 40 s.
`PartitionsQ` keeps its Hagis series. Past the exact-result cap of the combinatorial
heads (`2^31` bits of answer, `n` near `3.4*10^17`) both stay symbolic.

## Algorithm

partitions.c — IntegerPartitions

A faithful, efficient recreation of the Wolfram-Language IntegerPartitions. The whole surface collapses onto a single count-vector enumerator over an ordered set of allowed parts, run with exact GMP rational arithmetic so that integers, big integers, rationals and negative values are all handled by the same code path.

Forms:

```text
  IntegerPartitions[n]                     all partitions of n
  IntegerPartitions[n, k]                  into at most k parts
  IntegerPartitions[n, {k}]                into exactly k parts
  IntegerPartitions[n, {kmin, kmax}]       between kmin and kmax parts
  IntegerPartitions[n, {kmin, kmax, dk}]   kmin, kmin+dk, ... parts (dk < 0
                                           counts down from kmin to kmax)
  IntegerPartitions[n, kspec, sspec]       parts drawn only from sspec (a list,
                                           or a number s for Range[s])
  IntegerPartitions[n, kspec, sspec, m]    first m (m>0), last |m| (m<0), None,
                                           or a Take sequence {a}, {a, b}, {a, b, s}
```

n and the s_i may be rational and/or negative. Results are in reverse lexicographic order; within a partition the parts appear in the order of the reversed sspec (descending for the default Range[n]).

Ownership: this builtin only *reads* `res`. On every NULL return (bad arguments, ::undef, symbolic input) the evaluator keeps `res` unevaluated.

## Implementation notes

**Algorithm.** `builtin_partitionsp` returns `p(n)`, the number of unrestricted partitions
of `n`, dispatched by size at a threshold of `n = 1000`. Below it, `partitionsp_recurrence`
uses Euler's pentagonal-number-theorem recurrence `p(m) = sum_k (-1)^(k+1) [p(m - g1_k) +
p(m - g2_k)]` over the generalized pentagonal numbers `g_{1,2} = k(3k∓1)/2`, in exact GMP
integers. At or above it, `partitionsp_hrr` evaluates the non-recursive
Hardy–Ramanujan–Rademacher exact formula in MPFR, summing `W_k(n) · U(C/k)` terms (with
`C = (pi/6) sqrt(24n-1)`) and growing the term count `N` until the Rademacher truncation
bound `M(n, N) < 1/4` guarantees that rounding the real sum to the nearest integer is exact,
retrying at doubled precision if the rounding margin is thin. Without MPFR the HRR engine is
unavailable and the recurrence is the fallback; `p(n) = 0` for `n < 0`.

**Data structures.** The recurrence allocates a table of `n+1` `mpz_t`; the HRR path works
in `mpfr_t` at `~C/ln2 + 64` bits, so its working memory is `O(sqrt n)` bits rather than the
recurrence's `O(n sqrt n)`. Johansson's Algorithm 1 advances the Rademacher residue with
integer adds only, so a cosine is evaluated solely at the `O(sqrt k)` solutions. The result
is an `Integer`/`BigInt`. There is no ND/packed/`Compile` path — the answer is a bignum —
and `PartitionsP` is `Listable`, threaded by the evaluator.

**Complexity / limits.** The recurrence is `O(n^1.5)` operations with `O(n sqrt n)` bits of
storage — the reason a large `n` switches to HRR, which is `O(n^(3/4))` cosine evaluations at
tiny memory. A big-integer argument is rejected (unevaluated) because no table of that size
can be built; symbolic or non-integer arguments stay unevaluated; a wrong argument count
emits `PartitionsP::argx`.

- `Protected`, `Listable` — `PartitionsP[{2, 4, 6}]` → `{2, 5, 11}`.
- **`n < 1000`**: a table of `p(0..999)` filled at startup by Euler's
  pentagonal-number-theorem recurrence
  `p(m) = Σ_k (-1)^(k-1) [p(m - g_k) + p(m - g_k')]`, with `g_k = k(3k∓1)/2`
  (about 40k GMP additions). A loop over small `n` is therefore a copy:
  `Do[PartitionsP[i], {i, 300}]` takes 0.05 ms, against 7 ms before.
- **`n ≥ 1000`**: the **Hardy–Ramanujan–Rademacher** exact formula evaluated in
  MPFR (Johansson, arXiv:1205.5991):
  `p(n) = Σ_{k=1}^N √(3/k)·(4/(24n−1))·A_k(n)·U(C/k)`, with
  `U(x) = cosh x − sinh x / x` and `C = (π/6)√(24n−1)`.
  - The `A_k(n)` use Selberg's cosine-sum identity.
  - `N` comes from Rademacher's rigorous remainder bound, so the rounded sum is
    provably exact. Without MPFR the recurrence answers.
- **Machine surfaces**: the int64 prefix of the table (`p(n)` fits for
  `n ≤ 405`) is the one machine answer, shared by:
  - the scalar builtin;
  - the packed/NDArray kernel (`NDKU_PartitionsP`, on `AWARE` and `INT64_OK`),
    which takes 12 ms for 10⁶ elements;
  - `Compile[]` (`OP_PARTP_I`) at scalar and rank-1 shapes.

  Past `n = 405` the packed path declines and the List path answers in
  bignums, and the Compile VM bails to the interpreter.
- `p(0) = 1`; `p(n) = 0` for `n < 0`. A non-integer, symbolic or bignum argument
  stays unevaluated; the wrong number of arguments emits `PartitionsP::argx`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [N](../../arithmetic/N/), [PartitionsQ](../../number-theory/PartitionsQ/)

- G. E. Andrews, *The Theory of Partitions*, Cambridge University Press, 1998.
- H. Rademacher, "On the partition function p(n)", *Proc. London Math. Soc.* 43 (1937), 241–254 — the exact convergent series.
- F. Johansson, *Efficient implementation of the Hardy-Ramanujan-Rademacher formula*, LMS J. Comput. Math. 15 (2012) 341-359 (arXiv:1205.5991).
- H. Rademacher, *On the partition function p(n)*, Proc. London Math. Soc. 43 (1937) 241-254.
- Source: [`src/partitions.c`](https://github.com/stblake/mathilda/blob/main/src/partitions.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_nsum.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nsum.c)
- Tests: [`tests/test_partitions_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_partitions_review.c)
- Tests: [`tests/test_partitionsp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_partitionsp.c)

## Notes & additional examples

### The partition function

`PartitionsP[n]` counts the partitions of `n`. It grows super-polynomially — Hardy and
Ramanujan showed `p(n) ~ exp(π√(2n/3)) / (4n√3)` — so it cannot be found by enumeration at
large `n`. Mathilda evaluates the **Hardy–Ramanujan–Rademacher** convergent series, an exact
sum of analytic terms rounded to the nearest integer, giving `p(1000)` in an instant.
Ramanujan's congruences hold: `p(5k+4) ≡ 0 (mod 5)`, `p(7k+5) ≡ 0 (mod 7)`, `p(11k+6) ≡ 0
(mod 11)`.
