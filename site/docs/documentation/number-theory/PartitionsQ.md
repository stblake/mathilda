# PartitionsQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PartitionsQ[n]`**

the number q(n) of partitions of the integer n into distinct parts -- by Euler's theorem also the number into odd parts: q(0) = 1, q(n) = 0 for n \< 0, PartitionsQ\[100\] is 444793. Exact for any machine-integer n, by a table below 1000 and Hagis' Rademacher-type series above.

<details>
<summary>Notes</summary>

Listable; a packed integer list and Compile answer from the same int64 table while q(n) fits (n \<= 769). A non-integer or symbolic n stays unevaluated; the wrong number of arguments draws PartitionsQ::argx.

</details>

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Table[PartitionsQ[k], {k, 0, 20}]
Out[1]= {1, 1, 1, 2, 2, 3, 4, 5, 6, 8, 10, 12, 15, 18, 22, 27, 32, 38, 46, 54, 64}

In[2]:= PartitionsQ[100]
Out[2]= 444793
```

### Worked examples (1)

```mathematica
In[3]:= PartitionsQ[{2, 4, 6}]
Out[3]= {1, 2, 4}
```

### Applications (2)

```mathematica
In[4]:= PartitionsQ[10]
Out[4]= 10

In[5]:= PartitionsQ[6]
Out[5]= 4
```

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

**Algorithm.** `builtin_partitionsq` returns `q(n)`, the number of partitions of `n` into
distinct parts (equivalently, into odd parts; OEIS A000009), with the same size dispatch as
`PartitionsP` at a threshold of `n = 1000`. Below it, `partitionsq_recurrence` applies an
exact GMP recurrence derived from `prod(1 - x^k) Q(x) = prod(1 - x^(2k))`: the same
generalized-pentagonal homogeneous sum as `p(n)`, plus an inhomogeneous term `r(m) = (-1)^k`
whenever `m` is even and `m/2` is a generalized pentagonal number of index `k`. At or above
it, `partitionsq_hrr` evaluates the Hardy–Ramanujan–Rademacher / Hagis convergent series in
MPFR, `q(n) = (pi/sqrt(24n+1)) sum_(k odd) (1/k) A_k(n) I_1(pi sqrt(48n+2)/(12k))`, where
`A_k(n)` is a Dedekind-sum character sum and `I_1` is the modified Bessel function summed
from its everywhere-positive power series.

**Data structures.** The recurrence uses a table of `n+1` `mpz_t`; the HRR path works in
`mpfr_t` at `~pi sqrt(n/3)/ln2 + 96` bits, and the Dedekind sums `s(h, k)` are computed
exactly in `mpq_t` by `O(log k)` reciprocity. The result is an `Integer`/`BigInt`. There is
no ND/packed/`Compile` path, and `PartitionsQ` is `Listable`, threaded by the evaluator.

**Complexity / limits.** The recurrence is `O(n^1.5)` time and `O(n sqrt n)` bits. The Hagis
series has no clean closed-form remainder bound, so termination is convergence-driven: the
rounding is accepted only when the sum lies within `1/4` of an integer and the last term is
below `1/8` (so the unsummed tail cannot flip the rounding), growing the odd-`k` term count
and precision otherwise, with correctness pinned by an exhaustive HRR-equals-recurrence
cross-check in the unit tests. Big-integer arguments are rejected (unevaluated), `q(n) = 0`
for `n < 0`, and a wrong argument count emits `PartitionsQ::argx`.

- `Protected`, `Listable` — `PartitionsQ[{2, 4, 6}]` → `{1, 2, 4}`.
- **`n < 1000`**: a table filled at startup by the recurrence from
  `∏(1−x^k)·∏(1+x^k) = ∏(1−x^{2k})`:
  `q(m) = r(m) + Σ_k (−1)^(k−1) [q(m − g_k) + q(m − g_k')]`. Here
  `r(m) = (−1)^k` when `m/2` is the generalized pentagonal number `g_k`, and
  `0` otherwise.
- **`n ≥ 1000`**: the **Hardy–Ramanujan–Rademacher / Hagis** exact series in
  MPFR (Hagis, *Amer. J. Math.* 85 (1963) 213–222):
  `q(n) = (π/√(24n+1)) · Σ_{k odd} (1/k)·A_k(n)·I₁(π√(48n+2)/(12k))`, with
  `A_k(n) = Σ_{gcd(h,k)=1} cos(π(s(h,k) − s(2h,k)) − 2πnh/k)`.
  - **Exact angles.** `6k·s(h,k)` is an integer, so each Dedekind sum is run by
    reciprocity in double precision and rounded. An exact GMP fallback takes
    over if the rounding is not clean. Every angle is then the exact rational
    `πR/(6k)`.
  - **Per-term precision.** `|term_k| ≤ pref·e^(B/k)`, so each term is computed
    at its own magnitude plus guard bits. Most terms are summed in double, and
    only the first few dozen `k` need MPFR.
  - **Speed.** `q(10^4)` takes 0.0027 s and `q(10^5)` 0.024 s, against 0.125 s
    and 1.72 s before (0.034 s and 0.73 s for the reference). Over the same
    range the series now beats the recurrence from `n ≈ 700`.
  - **Termination.** As before, it is convergence-driven: the sum must lie
    within `1/4` of an integer and the last term must be below `1/8`.
    Correctness is pinned by the exhaustive series-equals-recurrence check up to
    `n = 1500` in `tests/test_partitionsq.c`; that suite went from 83 s to 4 s.
- **Machine surfaces**: as for `PartitionsP`. `q(n)` fits int64 for `n ≤ 769`
  (`OP_PARTQ_I`, `NDKU_PartitionsQ`).
- `q(0) = 1`; `q(n) = 0` for `n < 0`; a non-integer, symbolic or bignum
  argument stays unevaluated; `PartitionsQ::argx` for the wrong arity.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [PartitionsP](../../number-theory/PartitionsP/)

- G. E. Andrews, *The Theory of Partitions*, Cambridge University Press, 1998 — distinct-parts partitions and Euler's identity.
- P. Hagis, *Partitions into odd summands*, Amer. J. Math. 85 (1963) 213-222.
- H. Rademacher, *Topics in Analytic Number Theory*, Springer, 1973.
- Source: [`src/partitions.c`](https://github.com/stblake/mathilda/blob/main/src/partitions.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_partitions_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_partitions_review.c)
- Tests: [`tests/test_partitionsq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_partitionsq.c)

## Notes & additional examples

### Distinct parts equal odd parts

`PartitionsQ[n]` counts the partitions of `n` into **distinct** parts. Euler's celebrated
identity says this equals the number of partitions of `n` into **odd** parts — the
generating-function identity `∏ (1 + x^k) = ∏ 1/(1 - x^(2k-1))`. Contrast
[`PartitionsP`](PartitionsP.md), which counts *all* partitions.
