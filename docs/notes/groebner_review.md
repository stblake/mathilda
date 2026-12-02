# The Gröbner engines of Mathilda: a review

2026-12-02, at v0.6965 (fixes in v0.6967). Scope: every algorithm behind `GroebnerBasis`, the `Automatic` dispatch, `Eliminate`, and a comparison with FGb and msolve. The F5 plan that came out of it is [`f5_plan.md`](f5_plan.md); the benchmark commands, versions and raw results are in [`groebner_bench/`](groebner_bench/).

**Summary.**
- **No wrong answer was found in the engines that existed before this review.** About 3,000 differential comparisons agreed (random sparse and dense systems; Q, GF(7), GF(101), GF(32003), GF(2³¹−19); three orders; the elimination, `Integers`, `RationalFunctions` and parameter forms; `Eliminate`), and the new 885-case method suite checks each result three ways.
- The certificates of the multimodular routes were re-derived and are sound (§2).
- The review found:
  - **one hang**: a `TimeConstrained` that was not honoured, in the Lex-over-Q certificate, now fixed;
  - **two efficiency cliffs**: the FGLM size cap, now fixed, and the exact certificate of the DRL-over-Q route, open;
  - **one documentation error**: "GroebnerWalk", now fixed;
  - **a pre-existing leak on the TimeConstrained abort path** of `gb_core` (finding 7), open.
- **The new F5 had one wrong answer during development**: discarding singular elements is unsound with the add rewrite order. It was found by the differential fuzz, fixed before commit, and pinned by tests.

## 1. The dispatch

`GroebnerBasis[polys, vars, opts]` → `groebnerbasis.c:gb_core` parses the options, collects parameters, and builds `GBPoly`s in the requested order. Then:

| route | condition | engine |
|---|---|---|
| GF(p) | `Modulus -> p`, no elimination/parameters | `gbmod.c:gfp_buchberger` → `gb_flint.c:gb_flint_buchberger_mod` → `gf_basis(p)` → `gf_engine` → `gf_engine_mod_polys` → **F4** (`gb_f4.c:gb_f4_nmod`), or **F5** (`gb_f5.c:gb_f5_nmod`) under `Method -> "F5"`; nmod heap-division Buchberger (`gf_run`) if both decline; the classical uint64 Buchberger in `gbmod.c` if FLINT declines the order. Lex, zero-dimensional: DRL by F4/F5, then word-size FGLM (`gf_lex_mod_fglm` → `gf_fglm_mod`) |
| Z | `CoefficientDomain -> Integers` | `groebner.c:gb_strong_buchberger` (strong basis over a PID) |
| inexact Lex | `InexactNumbers[prec]`, zero-dimensional | `gb_flint.c:gb_flint_lex_inexact` (numeric FGLM, precision-checked) |
| walk | `Method -> "GroebnerWalk"`, plain form | `groebnerwalk.c:gb_groebner_walk`: the FLINT engine directly when it has the order (Lex, DRL, DegLex); the walk itself only for weight-matrix targets |
| Q (default) | everything else | `groebner.c:gb_buchberger` → `gb_flint_buchberger` → `gf_basis(0)`, below; `gb_buchberger_classic` (GMP `mpq`, normal strategy) for the orders FLINT does not have: block/elimination orders other than Lex, general weight matrices |

`gf_basis(0)` over Q, in order:
1. **DRL/DegLex.**
   1. A budgeted direct fraction-free Buchberger run (`gf_engine`: sugar, Gebauer–Möller, content-controlled normal form `gf_reduce_z`; budget 256 pairs, 1024 bits, 4 ms).
   2. Then the **multimodular route** `gf_modular_degree` → `gf_lift`: F4 images at 62-bit primes in batches of 1, 2, 4, 8, 16 on worker threads, CRT, rational reconstruction, certificates (a), (b), (c). If (c) fails, the leading monomials come from the homogenised ideal.
   3. Finally the exact engine.
2. **Lex.**
   1. The **shape route** `gf_lex_shape`: zero-dimensional ideals in shape position, univariate H and x_k − g_k(w) with g_k = A_k/B mod H by CRT and certified division.
   2. A budgeted direct run.
   3. The **modular Lex lift** `gf_modular_lex` (Lex images by FGLM per prime, or Lex F4 when positive-dimensional), certified against the certified DRL basis.
   4. Exact DRL + **exact FGLM** over Q (`gf_fglm`).
   5. Then the exact engine.

`Method -> "F4"` / `"F5"` skip the direct runs (the force-modular counter), and `"Buchberger"` switches F4 off. After this review, `gb_method_parse` and `gb_method_enter/leave` hold that vocabulary for both `GroebnerBasis` and `Eliminate`.

`RationalFunctions` (parameters in the coefficient field) computes a ring basis of Q[main, params] in a **block order** (Lex on main ≫ DRL on params), then `gb_rational_function_reduce` autoreduces over Q(params). That is sound: a Gröbner basis for a block order with main ≫ params is a Gröbner basis of the extension to Q(params)[main], because its leading coefficients in Q[params] become units.

## 2. Correctness

**Certificates of the multimodular routes** (`gf_lift`, `gf_verify_basis`, `gf_homog_hilbert`). Let C be the reconstructed candidate.
- (a) Every S-pair of C left by Gebauer–Möller reduces to 0 over Q, so C is a Gröbner basis of ⟨C⟩.
- (b) Every input reduces to 0 by C, so I ⊆ ⟨C⟩.
- (c) The Hilbert numerator of ⟨LM(C)⟩, which are the reference prime's leading monomials, equals that of ⟨Fʰ⟩ mod p.

The chain HF(⟨LM C⟩) ≤ HF_aff(I) = HF(Iʰ) ≤ HF(⟨Fʰ⟩_Q) ≤ HF(⟨Fʰ⟩_p) closes with equality, so ⟨C⟩ = I.

When (c) fails (components at infinity: cyclic-n, noon-n), the leading monomials of I come from a lifted DRL basis of the homogeneous K = ⟨Fʰ⟩ (t last). For K, (c) holds by construction, and a DRL basis of K dehomogenises to one of I. A candidate with those leading monomials that passes (a) and (b) is I's basis. Sound.

The Lex lift adds (c′): each candidate element reduces to 0 by the certified DRL basis, so ⟨C⟩ ⊆ I. Sound. This review replaces it, for a zero-dimensional I, by (c″): C passes (a) and (b), and ⟨LM C⟩ has exactly D = dim Q[x]/I standard monomials, D read off the certified DRL basis. Then dim Q[x]/⟨C⟩ = D, and with I ⊆ ⟨C⟩ the two ideals are equal. Also sound, and free.

The shape route certifies each quotient exactly (H divides N·B − d·A_k). The exact FGLM certifies by membership and staircase count. **No unsound shortcut** like the old quasidivrem trap was found.

**Findings, by severity:**

| # | severity | where | finding | status |
|---|---|---|---|---|
| 1 | **hang** (a `TimeConstrained` ignored) | `gb_flint.c:gf_memb_task` | certificate (c′) reduced each Lex element with `fmpz_mpoly_quasidivrem_ideal`: one uninterruptible FLINT call that scales by every leading coefficient (the trap the engine notes warn about). eco-9 Lex over Q ran **24 CPU-minutes** inside it under `TimeConstrained[..., 60]` | **fixed** v0.6967: (c″) for zero-dimensional ideals; elsewhere the content-controlled `gf_reduce_z_ws`, which polls the deadline every 64 steps. eco-9: hang → 13 s, same basis |
| 2 | wrong answer (new code, pre-commit) | `gb_f5.c:f5_reduce` | discarding a *singular* result (leading term divisible by an element of the same signature) is unsound with the **add** rewrite order: the rewriter of later signatures goes stale and their S-pairs are skipped. noon-5 mod p lost 7 of 72 elements. Over Q the certificate rejected the bad images, so no wrong answer escaped there | **fixed** before commit: singular results are kept as elements; regression test plus noon-4/noon-6 siblings |
| 3 | latent hang | `gb_flint.c:gf_verify_task` | certificate (a) still uses `quasidivrem_ideal` (one uninterruptible call per S-pair), because the content-controlled reducer was **4× slower** there (katsura-8: 4.2 → 16.7 s; it copies the remainder every step). A deadline is honoured between pairs, not inside one | open: needs a heap-based fraction-free reducer, or a linear-algebra certificate (§3) |
| 4 | wrong order, warned | `polynomialreduce.c` | `PolynomialReduce[..., Modulus -> p]` supports only Lex and DRL and silently reduces in Lex otherwise (with `PolynomialReduce::nimpl`) | **fixed** v0.6970: any order (`gb_divmod_mod`); `GroebnerBasis` computed DegLex mod p in Lex too, without a note -- fixed with it |
| 5 | semantics | `groebnerbasis.c` (Modulus) | a coefficient with a denominator divisible by p makes `Modulus -> p` compute the basis **over Q** with `GroebnerBasis::modpole`: the caller asked for GF(p) and gets a Q basis | **fixed** v0.6971: `GroebnerBasis::nmod`, unevaluated (with `::modp` for a non-prime modulus and GF(p) for the elimination form and parameters, which were Q too) |
| 6 | documentation | `docs/spec` | "GroebnerWalk converts a DRL basis along the Gröbner fan" was untrue for Lex/DRL/DegLex, which go to the FLINT engine directly | **fixed** in the spec |
| 7 | leak on abort | `groebnerbasis.c:gb_core` (and `gf_basis`'s `tc_check_deadline`) | a `TimeConstrained` that expires inside the engine unwinds (longjmp) past `gb_core`'s own allocations: the variable sets (`exprset_push_borrowed`, `push_var_list`), the abstracted atoms and the input `GBPoly`s. 300–2,300 bytes are definitely lost per abort, varying with where it lands; v0.6965 does the same (valgrind, §6) | **fixed** v0.6972: localized and fixed (see the changelog); natively 0 bytes over every abort tried |

## 3. Efficiency

**F4** (`gb_f4.c`):
- **Selection** is the normal strategy (all pairs of the minimal lcm degree; sugar in Lex), filtered by Gebauer–Möller: the chain criterion and the product criterion on new pairs, criterion B on old ones.
- **Symbolic preprocessing** gives every reducible column monomial one reducer row (the shortest element whose leading monomial divides it; every element ever added stays a reducer).
- **Matrix**: columns are numbered in decreasing order; pivot rows are the reducers, S-rows are reduced into a dense accumulator.
- **Arithmetic width**: for p < 2³² there is one word per column kept in [0, p²) with a branch-free borrow; otherwise two words with lazy 128-bit sums. Every new pivot joins the pivot set at once (the GBLA "known pivots, then echelon" structure, sequential).

The gaps against msolve, which is FGb's open F4:
- `f4_reducer` scans the whole basis for every column monomial, O(columns · |B|) per round;
- no Faugère–Lachartre ABCD split, so the known-pivot block is not reduced as a block;
- reduced S-rows are not inter-reduced in the matrix;
- no AVX2 or 32-bit packed rows;
- one thread.

Measured mod p, F4 is **1.1–2.2× msolve** on DRL (cyclic-7 1.15×, eco-10 1.1×, katsura-9 2.2×). That is close enough that the largest win per hour is elsewhere.

**Multimodular over Q**: the exact certificate (a) is the cliff. On katsura-8 DRL over Q it took 4.2 s of 6.7 s, against 2.0 s for all the F4 images and 0.2 s for CRT plus reconstruction (trace build, `-DGB_FLINT_TRACE`). A heap-based content-controlled reducer, or certifying the S-pairs by one Macaulay-style matrix over Q at the candidate's degree, is the next step. msolve does not certify at all: it is probabilistic.

**Lex over Q** returns the full Lex basis. For a zero-dimensional ideal in shape position that is D times the size of msolve's rational parametrization, so the Lex rows below are not like for like. katsura-7: 152 kbit of reconstructed quotient coefficients.

**FGLM**: dense, O(n·D³). The word-size version shared the exact FGLM's cap of D ≤ 600, so cyclic-7 (D = 924) and noon-6 (D ≈ 700) fell to a direct Lex F4 run and timed out at 60 s. **Fixed**: the mod-p cap now comes from memory, (nv+3)·D² words ≤ 2²⁴ per prime. noon-7 (D ≈ 2000) is still over it; sparse FGLM (Faugère–Mou) is the remedy.

**Threads**: the image batches ran up to 16 workers with no cap. `MATHILDA_MP_THREADS=k` now caps them (`src/linalg/mp_parallel.c`).

## 4. Measurements

Machine: 16 cores (Intel, macOS 15.7), shared, load 12–16 during every run. Mathilda single-threaded except the image batches (≤ 4 workers); msolve `-t 1`. Prime 2147483629. Times in seconds; 60 s cap, 3 GB cap. Commands are in [`groebner_bench/README.md`](groebner_bench/README.md). Raw data:
- [`msolve.txt`](groebner_bench/msolve.txt)
- [`mathilda_before.txt`](groebner_bench/mathilda_before.txt) (v0.6965)
- [`mathilda_after.txt`](groebner_bench/mathilda_after.txt) (v0.6967)

Under this load, repeated runs vary by up to ±40 %; compare ratios, not single digits.

"before" is v0.6965 and "after" v0.6967, both `Automatic`. F4 and F5 are v0.6967 with `Method -> "F4"` / `"F5"`, measured last on a quieter machine (load about 3). "> 60" is the cap; "hang" is the run that ignored its `TimeConstrained` (finding 1).

| case | msolve GF(p) DRL | before | after | F4 | F5 | Lex GF(p) before | after | msolve Q solve | Q DRL before | after | Q Lex before | after |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cyclic4 | 0.00 | 0.001 | 0.001 | 0.001 | 0.001 | 0.001 | 0.001 | 0.00 | 0.001 | 0.001 | 0.001 | 0.001 |
| cyclic5 | 0.01 | 0.003 | 0.002 | 0.002 | 0.001 | 0.003 | 0.003 | 0.04 | 0.017 | 0.014 | 0.022 | 0.018 |
| cyclic6 | 0.01 | 0.010 | 0.009 | 0.008 | 0.010 | 0.017 | 0.012 | 0.36 | 0.110 | 0.085 | 0.222 | 0.161 |
| cyclic7 | 0.24 | 0.457 | 0.404 | 0.275 | 0.883 | > 60 | 0.866 | 51.83 | 12.873 | 10.487 | > 60 | 35.810 |
| katsura4 | 0.00 | 0.002 | 0.002 | 0.001 | 0.001 | 0.002 | 0.002 | 0.01 | 0.003 | 0.004 | 0.007 | 0.005 |
| katsura5 | 0.00 | 0.005 | 0.004 | 0.002 | 0.002 | 0.003 | 0.004 | 0.02 | 0.020 | 0.018 | 0.037 | 0.027 |
| katsura6 | 0.01 | 0.017 | 0.014 | 0.010 | 0.009 | 0.014 | 0.011 | 0.06 | 0.098 | 0.069 | 0.332 | 0.224 |
| katsura7 | 0.02 | 0.062 | 0.046 | 0.037 | 0.037 | 0.063 | 0.044 | 0.25 | 0.723 | 0.444 | 4.660 | 3.202 |
| katsura8 | 0.11 | 0.356 | 0.234 | 0.193 | 0.217 | 0.402 | 0.264 | 1.94 | 6.889 | 3.652 | > 60 | > 60 |
| katsura9 | 0.62 | 1.638 | 1.634 | 1.375 | 1.152 | 2.177 | 2.108 | 13.20 | > 60 | > 60 | > 60 | > 60 |
| eco6 | 0.00 | 0.003 | 0.003 | 0.002 | 0.001 | 0.003 | 0.003 | 0.02 | 0.019 | 0.017 | 0.029 | 0.028 |
| eco7 | 0.01 | 0.007 | 0.007 | 0.004 | 0.003 | 0.005 | 0.006 | 0.03 | 0.055 | 0.050 | 0.163 | 0.116 |
| eco8 | 0.02 | 0.027 | 0.029 | 0.013 | 0.012 | 0.019 | 0.021 | 0.06 | 0.262 | 0.277 | 1.318 | 0.780 |
| eco9 | 0.05 | 0.098 | 0.128 | 0.054 | 0.059 | 0.091 | 0.106 | 0.35 | 1.573 | 1.625 | hang | 7.583 |
| eco10 | 0.24 | 0.740 | 0.468 | 0.265 | 0.299 | 0.723 | 0.539 | 2.42 | 27.634 | 15.625 | > 60 | > 60 |
| noon3 | 0.00 | 0.002 | 0.001 | 0.001 | 0.001 | 0.002 | 0.001 | 0.02 | 0.002 | 0.001 | 0.005 | 0.002 |
| noon4 | 0.00 | 0.007 | 0.003 | 0.002 | 0.003 | 0.009 | 0.004 | 0.09 | 0.023 | 0.004 | 0.088 | 0.033 |
| noon5 | 0.01 | 0.026 | 0.013 | 0.011 | 0.008 | 0.076 | 0.033 | 1.02 | 0.114 | 0.054 | 1.087 | 0.387 |
| noon6 | 0.06 | 0.175 | 0.073 | 0.067 | 0.048 | > 60 | 0.533 | 27.28 | 0.779 | 0.349 | > 60 | 9.883 |
| noon7 | 0.36 | 0.691 | 0.658 | 0.524 | 0.349 | > 60 | > 60 | > 60 | 3.661 | 5.212 | > 60 | > 60 |
| reimer3 | 0.01 | 0.001 | 0.001 | 0.001 | 0.001 | 0.001 | 0.001 | 0.01 | 0.001 | 0.001 | 0.002 | 0.002 |
| reimer4 | 0.01 | 0.003 | 0.003 | 0.002 | 0.003 | 0.002 | 0.002 | 0.04 | 0.020 | 0.020 | 0.029 | 0.028 |
| reimer5 | 0.02 | 0.016 | 0.015 | 0.016 | 0.086 | 0.017 | 0.062 | 0.63 | 0.315 | 0.523 | 0.619 | 1.011 |
| reimer6 | 0.15 | 0.155 | 0.280 | 0.151 | 10.750 | 0.428 | 0.774 | > 60 | 43.223 | > 60 | 58.304 | > 60 |

The "after" `Automatic` column ran beside three valgrind processes and a test build. Every row that looked slower was rerun back to back with both binaries at load 4.5, and they agree within noise:

| case | v0.6965 | v0.6967 |
|---|---|---|
| reimer-5 Lex GF(p) | 0.017 | 0.016 |
| reimer-5 DRL Q | 0.402 | 0.310 |
| reimer-6 DRL Q | 38.5 | 39.8 |
| noon-7 DRL Q | 2.89 | 2.87 |

The gains are where the fixes are:
- Lex GF(p) for cyclic-7: > 60 → 0.87 s.
- Lex GF(p) for noon-6: > 60 → 0.53 s.
- Lex Q: eco-9 hang → 7.6 s; noon-6 > 60 → 9.9 s; cyclic-7 > 60 → 36 s.

**F5 against F4** (GF(p), DRL):
- faster on katsura-9 (1.15 against 1.38 s) and noon-7 (0.35 against 0.52 s, msolve 0.36 s);
- level on eco and on small sizes;
- 3× behind on cyclic-7, which is not a regular sequence (36 zero reductions remain, see `gb_f5_nmod_stats`);
- 70× behind on reimer-6, which needs 1,963 signature elements for a 95-element reduced basis, all reduced one polynomial at a time. That is the case for the matrix form (phase 2) and the F5C interreduction (phase 3) of [`f5_plan.md`](f5_plan.md).


**FGb.** No FGb binary or library is available on this machine (it ships inside Maple, which is not installed). Its published figures (Faugère, "A new efficient algorithm for computing Gröbner bases (F4)", JPAA 139, 1999; the FGb benchmark page) are on hardware two decades old. msolve is the same group's current open F4, faster than FGb on these families in its own paper (Berthomieu–Eder–Safey El Din, ISSAC 2021). It is the comparison used here: to match FGb is to come within a constant of msolve.

**Where we stand, by family:**
- **katsura**: mod p 2.2× msolve with F4, 1.9× with F5 (F5 overtakes F4 from n = 8). Over Q, DRL is held back by certificate (a), and Lex by output size (shape position).
- **eco**: mod p about 2–3×. Over Q, DRL is dominated by (a), and Lex is now bounded (the hang is fixed).
- **noon**: mod p, F5 equals msolve at n = 7 (0.35 against 0.36 s), 1.5× faster than F4. Lex mod p now completes at n = 6 through FGLM.
- **reimer**: mod p DRL ≈ msolve with F4. Over Q, reimer-6 DRL takes 40 s for certificate (a): the worst case of §3. F5 is 5× (n = 5) to 70× (n = 6) behind F4 here: phases 2–3.
- **cyclic**: mod p 1.15× with F4 (F5 3× behind F4: not a regular sequence). Lex mod p at n = 7 now goes through FGLM. Q DRL needs the homogenised leading monomials (components at infinity).

## 5. `Eliminate`

**File and algorithm.** `src/poly/eliminate.c:builtin_eliminate`. Pre-passes (inverse functions, radical algebraisation, trig/exp/log kernels, Gaussian rationals) reduce the system to polynomials. Then one **Lex Gröbner basis** is computed with the elimination variables first (`gb_from_expr(..., GB_ORDER_LEX, n_elim)` → `gb_buchberger`), and the elements free of them are kept: the elimination theorem. Resultants are not used. The Lex basis goes through the FLINT routes of §1, so a zero-dimensional system gets the shape route or FGLM, and a positive-dimensional one gets Lex F4 per prime with the certified lift.

**Correctness.** Lex with the eliminated block first is an elimination order, and the kept elements are a Gröbner basis of the elimination ideal. The monomial-factor stripping only runs after a pre-pass rewrote the system (v0.6078). The differential fuzz compared `Eliminate` with the classical engine on 84 random systems with no mismatch.

**Efficiency.** Full Lex over every variable is more than elimination needs: a block order (DRL on the eliminated block ≫ DRL on the rest) gives the same elimination ideal with far less intermediate growth. The FLINT engine and F4 do not have block orders yet. Teaching F4 a two-block order (a two-row weight matrix in `gbm_cmp`) is the efficiency step for `Eliminate`, and it would also serve `GroebnerBasis`'s 3-argument form and `RationalFunctions`.

**Should `Eliminate` accept `GroebnerBasis`'s `Method`?** Recommendation: **yes, the shared vocabulary, passed through unchanged**. Implemented in v0.6967.
- An elimination *is* one Gröbner basis computation. The engine choice (F4, F5, Buchberger, walk) means exactly the same thing there, and a user who has found that `"F5"` or `"Buchberger"` suits a system for `GroebnerBasis` should be able to say so to `Eliminate` without learning a second vocabulary.
- One parser (`gb_method_parse`) and one engine bracket (`gb_method_enter/leave`) mean the two cannot drift. The f4na/f5na fallback notes and the TimeConstrained-safe counters come for free.
- Eliminate-specific methods (resultants, triangular decomposition) are a different axis: *how* to eliminate rather than which basis engine. If they are added, they belong in the same option as additional values (`"Resultant"`), not in a separate option. Nothing here forecloses that.
- The reference system's documented options for `Eliminate` do not include `Method` (to our knowledge they are `InverseFunctions` and `Mode`; there is no local reference installation to confirm `Options[Eliminate]`). So `Method` is a Mathilda extension. It is harmless to portable code, because the default `Automatic` is the behaviour without the option.

What changed: `Eliminate[eqns, vars, Method -> m]` with `m` in {`Automatic`, `"F4"`, `"F5"`, `"Buchberger"`, `"GroebnerWalk"`}. `Options[Eliminate] = {Method -> Automatic}`, an arity row (`Eliminate::optx`, `Eliminate::argr`), `Eliminate::bdmtd` for a bad value (unevaluated), and `Eliminate::f4na`/`f5na`. Tests: `test_eliminate_method` (every method gives the same eliminant on three systems, plus the messages) and leak checks.

## 6. Tests

Before this review: `tests/test_groebner.c` (69 test functions; the methods are covered by `test_method_f4_buchberger`, `test_f4_matches_buchberger`, the walk tests and the modular/shape route tests) and `tests/test_eliminate.c` (60).

Added: `tests/test_groebner_methods.c`. It runs 20 systems × 3 orders × 3 fields = **177 cases for each of Automatic, F4, F5, Buchberger and GroebnerWalk**: 885 bases, each checked for equality with Buchberger, the S-pair criterion under `PolynomialReduce`, and membership. On top of that:
- exact edge cases for every method;
- F5 signature statistics (no zero reduction on regular sequences);
- F5 edge inputs (p = 2, 3, duplicates, zero, the unit ideal);
- F5 over Q and its coverage note;
- method agreement on katsura-5/6, cyclic-5/6 and noon-4/5/6 mod 2³¹−19;
- `Eliminate`'s Method;
- leak checks.

The differential fuzz scripts are kept in [`groebner_bench/`](groebner_bench/) (`fuzz_gfp.m`, `fuzz_dense.m`, `fuzz_q.m`).

**Memory** (`MATHILDA_TC_SCALE=50 valgrind --leak-check=full ./Mathilda -file case.m`; the case is F5 over GF(p) and Q, F5 on a non-regular and a positive-dimensional ideal, F4 mod p, the Q route, and Eliminate with F5, the walk and a bad Method):

| run | definitely lost |
|---|---|
| startup only (`x;`) | 13,632 B |
| the case, 1× | 13,632 B |
| the case, 3× | 13,632 B |
| the case plus an F5 call aborted by `TimeConstrained`, 1× / 3× / again 1×, 1× | 14,256 / 13,632 / 15,884 / 13,888 B |
| v0.6965, the same aborted call with `"F4"` | 14,940 B |

The extra bytes come only from the aborted call and vary with where the abort lands: finding 7, pre-existing. `leaks --atExit` reports 0 leaks for 20 repetitions of F4 and of F5 over Q, and `assert_eval_leak_free` holds for F5 over GF(p) and Q and for Eliminate with F5 and with the walk.

## 7. After the follow-up (v0.6968–v0.6972)

GF(2147483629), DRL, the whole `GroebnerBasis` call (`run_mathilda.sh`, one thread) against msolve 0.11.0 (`run_msolve.sh … p gb`, `-t 1`), run back to back in one session on the same machine:

| case | msolve | v0.6967 Automatic (F4) | v0.6972 Automatic (hybrid) | v0.6972 "F4" | v0.6972 "F5" |
|---|---|---|---|---|---|
| katsura-8 | 0.07 | 0.175 | **0.047** | 0.075 | 0.045 |
| katsura-9 | 0.38 | 1.011 | **0.202** | 0.429 | 0.205 |
| eco-9 | 0.03 | 0.053 | **0.021** | 0.025 | 0.021 |
| eco-10 | 0.13 | 0.250 | **0.091** | 0.118 | 0.094 |
| noon-6 | 0.03 | 0.063 | **0.019** | 0.026 | 0.020 |
| noon-7 | 0.19 | 0.472 | **0.124** | 0.170 | 0.123 |
| cyclic-6 | 0.01 | 0.007 | **0.004** | 0.003 | 0.006 |
| cyclic-7 | 0.14 | 0.266 | **0.122** | 0.119 | 0.408 |
| reimer-5 | 0.01 | 0.014 | **0.008** | 0.006 | 0.038 |
| reimer-6 | 0.06 | 0.140 | **0.062** | 0.057 | 7.855 |

What changed, by commit:
- v0.6968, F4: reduced row echelon form per round, a column-split matrix with 32-bit storage, Barrett reduction, a linear monomial hash with threshold masks and reducer caching, and canonical output without re-evaluation.
- v0.6969: the matrix F5 and the hybrid, which is `Automatic` (see [`f5_plan.md`](f5_plan.md) §9).
- Finding 4 (v0.6970): `PolynomialReduce` divides in DegLex and weight-matrix orders over GF(p). `GroebnerBasis` computes DegLex mod p in DegLex; it was Lex without a word. A weight matrix mod p is `GroebnerBasis::modord`, unevaluated.
- Finding 5 (v0.6971): a denominator divisible by p is `GroebnerBasis::nmod`, unevaluated, as `Factor` does; a non-prime modulus is `::modp`, unevaluated. The elimination form and parameters under `Modulus` are computed over GF(p); they were computed over Q without a word. Primes up to 2^64 are accepted.
- Finding 7 (v0.6972): an aborted call holds nothing (see the changelog).

**Finding 3 / the DRL-over-Q certificate stays as it was.** Measured: katsura-8 over Q spends 2.46 s of 2.86 s in certificate (a) (four threads). The scale factor `quasidivrem` accumulates per S-pair stays near one leading coefficient (median 113 bits against 98-bit S-polynomials on katsura-7, at most 151), so nothing explodes there. The cost is the arithmetic of about 380 exact reductions per basis. Alternatives tried or costed:
- division by the monic candidate over Q (`fmpq_mpoly_divrem_ideal`): 20 % slower;
- lifting the division quotients from modular images and checking S = Σ q_k g_k by exact multiplication: the same products of the same sizes;
- commuting multiplication matrices (the border-basis criterion): D³n² rational operations at 745 bits;
- arguments from the Hilbert function alone: they bound dim Q[x]/I from above only, so they cannot replace (a) without a proof that the candidate lies in I.

A cheaper certificate needs a new idea, not an implementation. The GF(p) images, though, now come from the hybrid, so the image phase is faster (katsura-8: 215 ms of F4 images).

## 8. Threads and AVX2 (v0.6973–v0.6974)

GF(2147483629), DRL, the whole call, median of three runs per entry, all ten cases and four thread counts interleaved, msolve 0.11.0 `-t k` beside each Mathilda run (load 3.4–4.6 (1-minute average)). `Automatic` is the hybrid (F5 on regular sequences, single-threaded); `"F4"` is the threaded engine.

| case | threads | msolve | Automatic | "F4" |
|---|---|---|---|---|
| katsura-9 | 1 | 0.42 | 0.230 | 0.466 |
| katsura-9 | 2 | 0.28 | 0.207 | 0.340 |
| katsura-9 | 4 | 0.24 | 0.228 | 0.298 |
| katsura-9 | 8 | 0.24 | 0.241 | 0.234 |
| noon-7 | 1 | 0.20 | 0.133 | 0.206 |
| noon-7 | 2 | 0.19 | 0.124 | 0.184 |
| noon-7 | 4 | 0.19 | 0.127 | 0.168 |
| noon-7 | 8 | 0.18 | 0.122 | 0.167 |
| eco-10 | 1 | 0.14 | 0.091 | 0.129 |
| eco-10 | 2 | 0.12 | 0.093 | 0.103 |
| eco-10 | 4 | 0.11 | 0.093 | 0.087 |
| eco-10 | 8 | 0.11 | 0.091 | 0.088 |
| cyclic-7 | 1 | 0.14 | 0.120 | 0.128 |
| cyclic-7 | 2 | 0.11 | 0.115 | 0.108 |
| cyclic-7 | 4 | 0.11 | 0.102 | 0.102 |
| cyclic-7 | 8 | 0.11 | 0.099 | 0.097 |
| reimer-6 | 1 | 0.06 | 0.064 | 0.059 |
| reimer-6 | 2 | 0.05 | 0.060 | 0.059 |
| reimer-6 | 4 | 0.05 | 0.060 | 0.055 |
| reimer-6 | 8 | 0.05 | 0.061 | 0.059 |
| katsura-10 | 1 | 2.67 | 1.199 | 3.194 |
| katsura-10 | 2 | 1.73 | 1.151 | 2.091 |
| katsura-10 | 4 | 1.26 | 1.207 | 1.582 |
| katsura-10 | 8 | 1.15 | 1.104 | 1.218 |
| katsura-11 | 1 | 24.34 | 6.472 | 28.707 |
| katsura-11 | 2 | 12.84 | 6.248 | 16.624 |
| katsura-11 | 4 | 8.43 | 5.955 | 11.096 |
| katsura-11 | 8 | 6.06 | 6.650 | 8.396 |
| cyclic-8 | 1 | 1.95 | 1.976 | 1.985 |
| cyclic-8 | 2 | 1.40 | 1.442 | 1.420 |
| cyclic-8 | 4 | 1.20 | 1.232 | 1.138 |
| cyclic-8 | 8 | 1.00 | 1.083 | 1.084 |
| eco-12 | 1 | 5.27 | 3.771 | 5.724 |
| eco-12 | 2 | 3.15 | 3.754 | 4.229 |
| eco-12 | 4 | 2.47 | 3.727 | 3.285 |
| eco-12 | 8 | 2.60 | 3.749 | 3.057 |
| noon-8 | 1 | 1.60 | 0.972 | 1.343 |
| noon-8 | 2 | 1.23 | 0.982 | 1.362 |
| noon-8 | 4 | 1.21 | 0.998 | 1.090 |
| noon-8 | 8 | 1.17 | 0.966 | 1.179 |

v0.6972 against v0.6974 at one thread (`Automatic`; no regression is allowed):

| case | v0.6972 | v0.6974 |
|---|---|---|
| katsura-9 | 0.224 | 0.230 |
| noon-7 | 0.133 | 0.133 |
| eco-10 | 0.102 | 0.091 |
| cyclic-7 | 0.121 | 0.120 |
| reimer-6 | 0.062 | 0.064 |

Reading the tables:
- **One thread**: no regression from v0.6972. `Automatic` beats msolve on every case but reimer-6 (parity) and cyclic-8 (level), by 1.5–3.8× on katsura-10/11, eco-12 and noon-8.
- **F4 scales**: katsura-11 28.7 s at one thread, 16.6 / 11.1 / 8.4 s at 2 / 4 / 8; katsura-10 3.19 → 1.22 s. msolve scales further (katsura-11 24.3 → 6.06 s), because its whole pipeline is parallel. Here symbolic preprocessing (one shared hash table), the D-row echelon and the interreduction stay serial.
- **`Automatic` does not scale on regular sequences**: there it is F5, which is single-threaded (§9 of `f5_plan.md`). At 8 threads msolve draws level on katsura-11 (6.06 against 6.65 s) and cyclic-8 (1.00 against 1.08 s) and is ahead on eco-12 (2.60 against 3.06 s for F4, 3.75 s for `Automatic`). The smaller cases stay Mathilda's at every thread count.
- The D block is a few percent of a round on these families, so the AVX2 kernel and the scalar loop are within noise of each other here.
- Open: threading F5's batches; parallel symbolic preprocessing; a thread-aware choice between F5 and F4 under `Automatic` (eco-12 at 8 threads: F4 3.06 s, F5 3.75 s).
