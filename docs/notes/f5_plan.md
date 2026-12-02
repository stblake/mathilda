# F5 in Mathilda: plan

Status, 2026-12-02: phase 1 is implemented (`src/poly/gb_f5.c`, `GroebnerBasis[..., Method -> "F5"]`, v0.6967); phase 2 (the matrix form) and the F5C part of phase 3 are implemented in v0.6969, together with the Automatic hybrid (§9). The rest of phase 3 and phase 4 are open (§6). The companion review of the existing engines is [`groebner_review.md`](groebner_review.md), and the measurements are in [`groebner_bench/`](groebner_bench/).

## 1. The variant, and why

The recommendation is a **signature-based algorithm in the rewrite-basis formulation**: Eder and Roune, "Signature rewriting in Gröbner basis computation" (ISSAC 2013), Algorithm RB in Eder and Faugère's survey (J. Symb. Comp. 80, 2017). It uses position-over-term signatures and the "add" rewrite order, and the principal syzygies (Faugère's F5 criterion) plus every reduction to zero feed the syzygy criterion. Gao–Volny–Wang's same-index Koszul syzygies were tried and dropped: on all five families they discarded nothing the rest did not, and recording one per pair of elements cost a scan of the syzygy list each time. Its linear algebra becomes Faugère's matrix F5 in phase 2.

The alternatives, and why they were not chosen:

| variant | why not (as the core) |
|---|---|
| Faugère's original F5 (2002) | Its rewritten criterion is the add-order rewrite criterion in disguise, but the bookkeeping (rules lists, incremental phases) is hard to get right. Its correctness and termination proofs for non-regular input arrived only a decade later. RB states the same criteria in a few lines. |
| F5C (Eder–Perry) | Interreduces the basis between incremental steps. The gain is real but small next to the matrix form, and it complicates signatures (the basis has to be re-signed). It can be added on top of RB later. |
| GVW / G2V | Its cover criterion and "eventually super top-reducible" test amount to the RB criteria with a different rewrite order (the "rat" order: smallest leading monomial). The add order needs no per-pair leading-monomial comparison. |
| SB (Roune–Stillman), "rat" rewrite order | It produces fewer elements than the add order, but every rewrite check needs a leading-monomial comparison per candidate rewriter. Worth trying in phase 3 as a switch: `f5_rewriter` is the only function that changes. |
| Arri–Perry | Equivalent to SB with the rat order. |

Position over term (PoT) is chosen because it makes the computation incremental: all of ⟨f₁..f_{i−1}⟩ is finished before e_i. That gives the **F5 criterion** exactly: lm(g) e_i is a syzygy signature for every g of index < i. It is also the setting of Faugère's theorem that a regular sequence has no reduction to zero.

## 2. Where it beats F4

- **Regular sequences** (katsura-n, eco-n, noon-n, reimer-n, generic dense systems). F4 reduces a large share of its rows to zero. msolve, which is F4, reports 1708 zero reductions on katsura-9 and 2024 on cyclic-7 (see [`groebner_bench/msolve.txt`](groebner_bench/msolve.txt)). In F5 no S-pair of a regular sequence reduces to zero. The unit test `test_f5_regular_sequence_no_zero_reduction` pins `zero == 0` on katsura-4 and on three generic quadrics.
- **Overdetermined and positive-dimensional ideals** still gain from the syzygy and rewrite criteria, but zero reductions remain there (cyclic-n is not regular).
- **Where it does not beat F4**: dense high-degree systems whose signature basis is far larger than the reduced one. Reimer-6 needs 1,963 signature elements for 95, and is 70× slower in phase 1, because F4 batches those reductions into one matrix while phase 1 reduces one polynomial at a time and never interreduces. That is the job of phases 2–3.

## 3. Data structures (phase 1, as built)

| structure | where | what |
|---|---|---|
| `GbMons` monomial table | `src/poly/gb_mons.h` (shared with F4) | interned exponent vectors with degree, divisibility mask and hash; dense ids |
| `F5Elt` | `gb_f5.c` | monic polynomial as (monomial id, `ulong` coefficient) arrays, descending; signature `sm · e_si` |
| S-pair heap `F5Pair` | `gb_f5.c` | min-heap by signature; `gen` is the generating element (or the input for e_i) |
| syzygy signatures `F5Syz` | `gb_f5.c` | per index, a minimal set of monomial ids (principal syzygies and zero reductions) |
| divisor cache | `gb_f5.c` | per monomial id, the elements whose leading monomial divides it, extended as the basis grows (elements are never removed) |
| reduction accumulator | `gb_f5.c` | dense `ulong` coefficient per monomial id plus a max-heap of live ids (the shape of F4's interreduction) |

**Coefficient domains.**
1. GF(p) for any word-size prime. This is native.
2. Q, through the existing **certified multimodular route** of `gb_flint.c`. `Method -> "F5"` raises `gb_f5_counter()`, and `gf_engine_mod_polys`, the single GF(p) hook that every route goes through, then calls `gb_f5_nmod` instead of `gb_f4_nmod`. The images are lifted by CRT and rational reconstruction exactly as for F4, and are **certified independently of the engine that produced them**:
   - (a) every S-pair of the candidate reduces to 0 over Q;
   - (b) every input reduces to 0;
   - (c) the Hilbert numerator of ⟨LM(G)⟩ equals that of ⟨Fʰ⟩ mod p, or the leading monomials come from the homogenised ideal.

   So a wrong F5 image can make the lift fail or retry, but it cannot produce a wrong answer over Q. That happened during development: the noon-5 bug below gave wrong GF(p) bases, and the Q results stayed correct.

## 4. Sharing the F4 machinery

- **Phase 1 (done).** It shares the monomial table (`gb_mons.h`, moved out of `gb_f4.c`), the heap, and F4's finishing step (`gb_f4_reduce_nmod`: minimalisation and interreduction, factored out of `gb_f4_nmod`). F5 hands it a Gröbner basis and gets the reduced basis back. It also shares the GF(p) hook, the TimeConstrained discipline (`tc_deadline_passed` polls, no global writes, so it runs on the multimodular worker threads) and the method counters.
- **Phase 2 (matrix F5).** For each signature degree, `f4_round`'s symbolic preprocessing builds the rows: the S-pair rows `(T/sig(r)) · r` for the surviving signatures, plus reducer rows `u · g`. Each reducer row's signature is `u · sig(g)`. Rows are ordered by **signature**, not by leading column. A row may be eliminated only by rows of smaller signature (signature-safe Gaussian elimination: process rows in increasing signature and reduce each by the pivot rows above it). F4's dense accumulator, the lazy p² accumulation and the column numbering are reused unchanged. Only the row order and the pivot admissibility test change: a pivot row is admissible for a row of signature T when its own signature is < T. Its reducer is the shortest admissible one.

## 5. Interaction with FGLM

F5 only replaces the engine that produces the DRL basis. The Lex routes stay as they are: GF(p) Lex through `gf_lex_mod_fglm`, and Q Lex through the shape route, the modular Lex lift and exact FGLM, all of which start from `gf_engine*` and so pick up F5 under `Method -> "F5"`. A signature basis carries extra information FGLM could use (for a regular sequence the staircase follows from the Hilbert series without the basis). Phase 4 can exploit that by sizing D before the matrices are built.

## 6. Phases and gates

| phase | content | files / functions | gate |
|---|---|---|---|
| 1 ✔ | RB core over GF(p): PoT, principal syzygies, add-order rewriting, regular reduction, singular results kept as rewriters; `Method -> "F5"` over GF(p) and over Q (multimodular, certified) | `gb_f5.c` (`gb_f5_nmod_stats`, `f5_add`, `f5_reduce`, `f5_rewriter`, `f5_divisors`), `gb_f4.c` (`gb_f4_reduce_nmod`), `gb_mons.h`, `gb_flint.c` (`gf_engine_mod_polys`), `groebnerbasis.c` (`gb_method_*`) | `groebner_methods_tests`: 177 cases per method; zero reductions = 0 on regular sequences; differential fuzz vs Buchberger/F4 (≈ 3000 comparisons, 0 mismatches); leak-free |
| 2 ✔ (v0.6969) | matrix F5: one signature degree per matrix, signature-ordered rows, F4's reducer/accumulator | `gb_f5.c` `f5_round` (new), reusing `f4_round`'s preprocessing via a shared `gb_f4_internal.h` | F5 ≤ 1.0× F4 time on katsura-8..10, eco-9..11, noon-6..8, reimer-5..6 mod p; ≤ 1.5× msolve |
| 3 (F5C ✔, opt-in) | rewrite-order switch (add / rat), F5C interreduction between indices, Buchberger-criterion pre-filter of S-pairs of equal index | `f5_rewriter`, `f5_add` | fewer elements than phase 2 on cyclic-n; no regression > 5 % |
| 4 | signature-based Hilbert sizing for FGLM; homogeneous fast path (signature degree = polynomial degree) | `gb_flint.c` FGLM entries | Lex mod p ≤ 1.5× msolve's FGLM on katsura-9/10 |

**Performance targets per family (GF(p), DRL, single thread), against msolve 0.11.0:**

| family | phase 1 (measured) | phase 2 target | phase 4 target |
|---|---|---|---|
| katsura-n | faster than F4 from n = 8; 1.9× msolve at n = 9 | ≤ 1.5× msolve | ≤ 1.2× msolve |
| eco-n | ≈ F4; 1.25× msolve at n = 10 | ≤ 1.2× msolve | ≤ msolve |
| noon-n | 1.5× faster than F4; = msolve at n = 7 | ≤ msolve | ≤ msolve |
| reimer-n | 5× (n = 5) to 70× (n = 6) F4 | ≤ F4 | ≤ 1.5× msolve |
| cyclic-n | 3× F4 at n = 7 | ≤ 1.5× F4 | ≤ 2× msolve |

## 7. Test plan

1. **Per-method table** (`tests/test_groebner_methods.c`). It runs 20 systems: the five families at small sizes, the zero ideal, the unit ideal, principal ideals, two non-regular sequences, positive-dimensional ideals, a linear system, redundant generators, a univariate gcd, high degree and rational coefficients. Each runs under three orders and three fields (Q, GF(32003), GF(7)), 177 cases per method, every one checked by:
   - equality with Buchberger;
   - the S-pair criterion under the independent `PolynomialReduce`;
   - input membership.
2. **F5 internals.** `gb_f5_nmod_stats`: zero reductions = 0 on regular sequences; the edge inputs (duplicates, zero polynomials, the unit ideal, monomial ideals, p = 2 and 3) agree with F4.
3. **Regression and soundness siblings.** noon-5 mod p, which lost 7 of its 72 elements when singular results were discarded, is pinned, together with noon-4 and noon-6. katsura-5/6 and cyclic-5/6 must agree across F4, F5 and Buchberger.
4. **Over Q**: `Method -> "F5"` equals Buchberger. An uncovered form (Integers) notes `GroebnerBasis::f5na`, and the F5 counter survives a TimeConstrained abort.
5. **Differential fuzz** (kept in [`groebner_bench/`](groebner_bench/)): random sparse and dense systems, all three orders, p ∈ {7, 101, 32003, 2147483629}, F5 and F4 against Buchberger. Run before every change to `gb_f5.c`.
6. **Memory**: `assert_eval_leak_free` on F5 over GF(p) and Q and on Eliminate with each method; valgrind at 1× and 3×.

## 8. Known limits (phase 1)

- Polynomial-at-a-time reduction: dense high-degree systems (reimer) are slow. This is phase 2.
- No interreduction of the signature basis between indices (F5C). This is phase 3.
- Exponents are limited to 2²⁰, as in F4; beyond that F5 declines and Buchberger runs, with `f5na` under `Method -> "F5"`.
- Block and weight-matrix orders are not covered, as in F4. `Method -> "F5"` then notes `f5na`.

## 9. Phases 2–3 as built (v0.6969)

**The matrix form** (`f5_batch`). The S-pairs are taken in batches: every pending signature of the current input index and signature degree (the degree of the signature monomial; within one index, a degree order orders signatures by degree first). Each survivor of the syzygy and rewrite criteria is an S-row (T/sig(r)) r. Symbolic preprocessing gives every column monomial m the reducer row (m/lm g) g of **smallest signature** over the elements g with lm(g) | m, and keeps it only if that signature is below the batch's largest: no S-row could use it otherwise. Among elements of a smaller index, all of which may reduce every row of the batch (position over term), the shortest is taken. The rows are eliminated in increasing signature by F4's kernel (`gb_mat_*`, `gb_f4_internal.h`), registering a row's pivot only after every row of smaller signature, and rows of equal signature together, so a row is reduced only by rows of strictly smaller signature: regular reduction. A reducer row whose column already has a pivot is dropped (a smaller signature leads there). A zero S-row is a syzygy; any other is an element, singular ones included, as in phase 1.

**Why the result equals the sequential loop, and the one case where it would not.** The rows of one index and one signature degree cannot reduce each other by multiples: a multiple has a larger signature degree, hence (same index) a larger signature. So each batch result is what the sequential loop would compute, provided it is added in signature order and no element added earlier in the batch creates an S-pair whose signature lies below a result still to be added. Such a pair arises when a reduction drops the degree (an element whose leading monomial has a smaller degree than its signature: affine input). It is detected after each addition (the heap's smallest pair against the next result), and the rest of the batch is queued again, to be redone after that pair. msolve's signature mode avoids the case by refusing affine input ("Input system must be homogeneous").

**What it costs and gains** (GF(2147483629), DRL, the engine alone: a C driver that parses the `.ms` files of `docs/notes/groebner_bench/gen.py` into `nmod_mpoly` and calls `gb_f4_nmod` / `gb_f5_nmod_stats` / `gb_f5_nmod_hybrid` directly, so no conversion or output is timed):

| case | F4 | phase 1 | matrix F5 | redone pairs |
|---|---|---|---|---|
| katsura-9 | 0.376 | 0.759 | 0.141 | 0 |
| noon-7 | 0.115 | 0.075 | 0.072 | 0 |
| eco-10 | 0.094 | 0.182 | 0.070 | 0 |
| cyclic-7 | 0.096 | 0.582 | 0.380 | 4575 |
| reimer-6 | 0.039 | 6.262 | 7.541 | 10669 |

On the regular sequences no batch is redone and the matrix F5 is the fastest engine here (katsura-9 2.6× faster than F4). On reimer and cyclic the redone batches dominate, which is what the hybrid is for.

**F5C** (`f5_interreduce_lower`, opt-in `MATHILDA_GB_F5C`). At each new index the lower-index elements are replaced by the reduced Gröbner basis of the inputs before it. At that moment the queue holds only input pairs, so renumbering the elements is safe. Measured, it is slower everywhere (katsura-9 0.14 → 0.21 s, eco-10 0.07 → 0.09 s, cyclic-7 level): the reduced lower basis is denser than the sparse signature elements it replaces, and the longer reducer rows cost more than the fewer elements save.

**The hybrid** (`gb_f5_nmod_hybrid`, `Automatic`). The matrix F5 runs index by index. At the first index where a row reduces to zero or a batch is cut short, the finished indices, a Gröbner basis of the inputs before that index, seed F4 (`gb_f4_nmod_seeded`, whose seed pairs are known to reduce to zero by Buchberger's criterion) together with the remaining inputs. Nothing is lost on regular sequences, and on reimer-6 and cyclic-7 the hand-over comes at index 4 or 5 after a few milliseconds.

**Not done:** the add/rat rewrite-order switch, the Buchberger-criterion pre-filter of equal-index pairs, and phase 4 (signature-based Hilbert sizing for FGLM, a homogeneous fast path). The degree-drop redo could be avoided altogether by homogenising, at the price of the components at infinity (cyclic-n); with the hybrid it no longer matters for `Automatic`.

**Threads (v0.6973).** F4's rounds run on worker threads (the S-rows by the known pivots, independently); F5's batches do not: a row of a batch may be reduced by every row of smaller signature, the earlier S-rows' results included, so the rows are not independent as F4's are. A two-phase form (reducer rows first, in parallel; then the S-row results in signature order) would reduce some rows by a different admissible pivot than the sequential batch does. That is still a valid regular reduction, but it gives different elements, and the equality argument above would have to be made again. Open.
