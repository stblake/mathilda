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

## 9. Where the time goes: the G3.0 phase profile (v0.7014)

2026-12-05, step G3.0 of the G3 plan (`tasks/todo.md`): measure before coding G3.1–G3.7. (The plan called this §8; §8 was already taken by the threads table.) Every number here is one thread (`MATHILDA_MP_THREADS=1`), the inputs of benchmark 272 (`benchmarks/272-groebner-sympy-thread/run.py`, `system()`), an Intel i9-9880H with a load average of 2–6 from other jobs. grobx times are grobx's default mode from `results/tables.md`.

### 9.1 The instrument

`MATHILDA_GB_PROFILE=1` prints, on stderr after each outermost `GroebnerBasis` call, an exclusive phase table: every instant of the call is charged to exactly one phase. The phases are switched, not nested (`src/poly/gb_prof.h`). A phase entered inside another, such as the input conversion inside a Q image inside the lift, is subtracted from the outer one. Below the table it prints the counts: matrices, rows (reducer, to reduce, reduced to zero), columns, entries, monomial products, the monomial table's size and mean probe length, and for the Q lift the images, their cost, the CRT modulus and the bits the lifted basis needs. `=2` adds one line per F4 round or F5 batch. `=3` adds the row census used in §9.5. Its cost is charged to its own phase.

- **Cost when off.** One load and one branch per phase switch, at most one switch per matrix row. katsura-10 mod 65521, best of five runs of five calls, six alternations: v0.7014 1.063 s, instrumented 1.067 s; medians 1.083 and 1.071 s. That is no measurable difference.
- **Cost when on.** About 1 %: katsura-10 1.188 s profiled against 1.17–1.19 s unprofiled.
- **Threads.** The counters are plain globals, so the profile turns itself off, with a note, when the call could use worker threads.
- **Messages.** It is a developer table in the `MATHILDA_DISPATCH_STATS` family, not a message. `make check-messages` passes.
- **Cross-check with `sample`.**
  - katsura-11 mod 65521: `f5_row_monomials` 3733 samples and `gb_mat_reduce` 2281, a ratio of 1.64. The profile's products and sparse-reduction phases are 2166 and 1373 ms, a ratio of 1.58. The output build shows up as `gb_canon_row_cmp`, 549 samples, with `expr_compare` and the allocator.
  - katsura-9 over Q (unproven): 2271 and 1589 samples, a ratio of 1.43. The profile gives 872 and 620 ms, 1.41.
  - The timers do not mislead.

### 9.2 Phase shares

Percent of the whole call. The `ms` column is the profiled call (best of two calls, or the mean of 40 calls for the small inputs).
- **Columns.**
  - "Expr in+out" is the builtin's own work, `Expr → GBPoly` and the output list (almost all of it is the output).
  - "convert" is `GBPoly ↔ nmod/fmpz_mpoly ↔ the engines' monomial table`.
  - "symb. other" includes basis add and round cleanup.
  - "D + echelon" is F4's D block and its back-substitution.
  - "Q checks" is candidate against the next prime plus the input check (b).
- **No time outside the builtin.** `AbsoluteTiming` and the profile total agree to within 1 % on every case. The phases outside the engine (Expr and convert) are inside the builtin.

GF(65521), grevlex, `Automatic` (the hybrid: F5 throughout on katsura, eco and noon; F5 then F4 on cyclic and reimer):

| case | ms | Expr in+out | convert | pairs | mon. products | reducer search | symb. other | assembly | sparse red. | D + echelon | final interred. |
|---|---|---|---|---|---|---|---|---|---|---|---|
| katsura-11 | 6446 | 19 | 11 | 4 | 31 | 2 | 4 | 4 | 20 | — | 4 |
| katsura-10 | 1105 | 24 | 15 | 5 | 27 | 2 | 4 | 4 | 14 | — | 6 |
| eco-12 | 3752 | 8 | 6 | 6 | 19 | 4 | 4 | 4 | 8 | — | **41** |
| cyclic-8 | 1869 | 3 | 1 | 5 | 17 | 1 | 2 | 1 | **58** | 9 | 2 |
| noon-8 | 925 | **30** | 12 | 13 | 8 | 16 | 5 | 4 | 3 | — | 9 |
| reimer-6 | 74 | 17 | 5 | 2 | 26 | 3 | 8 | 5 | 25 | 4 | 3 |

Q, grevlex, `Method -> {Automatic, "Certify" -> False}`:

| case | ms | Expr in+out | convert | pairs | mon. products | reducer search | symb. other | assembly | sparse red. | D + echelon | final interred. | CRT + RR | Q checks |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| katsura-9 | 3247 | 2 | 11 | 5 | 20 | 2 | 4 | 3 | 28 | — | 6 | **17** | 1 |
| reimer-6 | 533 | 2 | 2 | 2 | 20 | 2 | 6 | 4 | **45** | 6 | 2 | 5 | 2 |
| eco-11 | 3649 | 2 | 9 | 9 | 18 | 5 | 5 | 4 | 18 | — | **26** | 4 | <1 |
| noon-8 | 2364 | 12 | 10 | 16 | 9 | 19 | 6 | 4 | 5 | — | 11 | 6 | 2 |
| cyclic-7 | 2275 | 1 | 1 | 6 | 10 | 1 | 2 | 1 | **54** | 22 | 1 | 2 | <1 |

Small inputs, the mean of 40 calls after 10 warm-up calls. "Q direct" is the budgeted fraction-free run over Q that `gf_basis` tries before the lift.

| case | ms | grobx ms | Expr in+out | convert | pairs | mon. products | reducer search | symb. other | assembly | reduction | final interred. | Q direct | CRT + RR |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cyclic-5 mod p | 0.63 | 1.2 | 26 | 21 | 10 | 8 | 6 | 15 | 5 | 4 | 6 | — | — |
| cyclic-5 Q | 3.48 | 2.1 | 5 | — | — | — | — | — | — | — | — | **95** | — |
| reimer-4 mod p | 1.50 | 0.9 | 14 | 9 | 10 | 14 | 9 | 20 | 9 | 13 | 2 | — | — |
| reimer-4 Q | 8.98 | 1.7 | 3 | 4 | 5 | 7 | 4 | 10 | 4 | 9 | 1 | **48** | 2 |
| eco-8 mod p | 5.31 | 2.2 | 20 | 20 | 10 | 10 | 7 | 12 | 7 | 5 | 10 | — | — |
| eco-8 Q | 20.7 | 6.1 | 5 | 12 | 7 | 7 | 5 | 9 | 6 | 5 | 8 | **28** | 5 |

GF(2), grevlex, `Automatic` (F4 since v0.7014):

| case | ms | grobx ms | pairs | mon. products | sparse red. | D + echelon | other |
|---|---|---|---|---|---|---|---|
| mq18 | 378 | 17 | 7 | 8 | **65** | 13 | 7 |
| mq20 | 1052 | 42 | 8 | 7 | **62** | 20 | 3 |

Lex (DRL, then FGLM, then the output):

| case | ms | grobx ms | DRL images / engine | FGLM | shape-route quotients over Q | output Expr | other |
|---|---|---|---|---|---|---|---|
| katsura-7, Q unproven (shape route) | 3406 | 11700 | 5 | 10 | **83** | <1 | 2 |
| noon-5, Q unproven (modular Lex lift) | 441 | 139 | ~8 | **79** | — | <1 | ~12 (direct 4, checks 3, CRT + RR 2, conversions 2) |
| eco-8 mod 65521 (mean of 15) | 8.8 | 4.1 | 50 | **32** | — | 4 | 13 (conversions) |

Counts (mod 65521 unless marked):

| case | matrices | reducer rows | rows to reduce (zero) | entries | monomial products | table | mean probe | output terms |
|---|---|---|---|---|---|---|---|---|
| katsura-11 | 67 F5 | 97,787 | 2,048 (0) | 98.5 M | 77.6 M | 32,818 × 12 vars | 1.16 | 1,481,323 |
| katsura-10 | 56 F5 | 36,543 | 1,024 (0) | 19.3 M | 14.7 M | 13,022 × 11 | 1.34 | — |
| eco-12 | 73 F5 | 179,213 | 1,866 (0) | 37.5 M | 25.7 M | 30,522 × 12 | 1.44 | 400,221 |
| cyclic-8 | 12 F5 + 35 F4 | 45,076 | 7,283 (5,757) | 14.3 M | 14.3 M | 28,347 × 8 | 1.38 | 93,501 |
| noon-8 | 64 F5 | 107,635 | 1,567 (0) | 2.4 M | 2.0 M | 45,668 × 8 | 1.27 | 408,695 |
| reimer-6 | 14 F5 + 22 F4 | 10,413 | 652 (436) | 1.1 M | 1.1 M | 3,577 × 6 | 1.39 | 20,997 |
| mq20 mod 2 | 6 F4 | 9,033 | 5,722 (4,592) | 1.9 M | 1.9 M | 10,848 × 20 | 1.25 | 32 |

The hash table is not the problem: the mean probe is 1.2–1.4 slots. A product costs 28 ns on katsura-11 (2166 ms / 77.6 M). That is the 12-word exponent copy and add (96 bytes), the hash compare, then the 12-word equality test.

### 9.3 Against msolve: matrix sizes (G3.2)

msolve 0.11.0, `-t 1 -g 2 -v 2`, the same inputs mod 65521. msolve's entries are rows × columns × its printed density, summed over rounds.

| case | Mathilda rows | Mathilda entries | msolve rows | msolve entries | msolve zero rows | msolve time (linear algebra) | Mathilda time |
|---|---|---|---|---|---|---|---|
| katsura-10 | 37,567 | 19.3 M | 70,111 | 11.9 M | 3,934 | 2.21 s (1.74) | 1.11 s |
| katsura-11 | 99,835 | 98.5 M | 179,275 | 50.8 M | 8,807 | 19.2 s (16.9) | 6.45 s |
| eco-12 | 181,079 | 37.5 M | 182,495 | 27.1 M | 6,236 | 4.53 s (3.31) | 3.75 s |
| cyclic-8 | 52,359 | 14.3 M | 46,795 | 14.5 M | 5,770 | 1.76 s (1.03) | 1.87 s |
| noon-8 | 109,202 | 2.4 M | 355,621 | 9.3 M | 7,886 | 1.31 s (0.45) | 0.93 s |

- **Rows.** F5 builds about half of msolve's rows on katsura and a third on noon, and it has no zero reductions.
- **Entries.** F5's rows are longer: katsura-11 has 1.9× msolve's entries and eco-12 1.4×. The F5 reducer for a monomial is the one of smallest signature, not the shortest. Each of its 67 batches (one per index and degree, against msolve's 12 rounds) rebuilds its reducers from scratch.
- **The row census** (`MATHILDA_GB_PROFILE=3`) asks of every row u·g built in a run whether (g, u) was built before in the same run:

| case | rows u·g (u ≠ 1) | product terms | exact repeats: rows / share of terms | a divisor t \| u built before: rows / terms |
|---|---|---|---|---|
| katsura-11 | 87,090 | 77.6 M | 58,162 / **61 %** | 22,846 / 25 % |
| katsura-10 | 31,780 | 14.7 M | 20,447 / 58 % | 8,358 / 25 % |
| eco-12 | 160,849 | 25.7 M | 125,127 / **68 %** | 29,671 / 17 % |
| cyclic-8 | 50,618 | 13.2 M | 14,533 / 11 % | 27,455 / 49 % |
| noon-8 | 106,849 | 2.0 M | 68,091 / 46 % | 34,797 / 22 % |
| reimer-6 | 10,226 | 1.0 M | 6,360 / 54 % | 2,917 / 28 % |
| katsura-9 Q (all 14 images) | 154,364 | 39.1 M | 95,004 / 55 % | 39,004 / 24 % |
| eco-11 Q | 324,800 | 28.4 M | 238,098 / 61 % | 66,857 / 18 % |
| cyclic-7 Q | 107,327 | 12.1 M | 23,617 / 9 % | 49,027 / 39 % |
| mq20 mod 2 | 12,988 | 1.7 M | 734 / 2 % | 4,231 / 11 % |

On the F5 families more than half of all monomial products recompute a row an earlier batch already built. A per-run cache keyed by (element, multiplier) removes them outright. On the F4 families (cyclic, mq) exact repeats are rare: the gain there is msolve's Simplify, which reuses the reduced row of a divisor (the last column). That changes the matrices, and its effect cannot be read from this profile.

### 9.4 Q: primes, images and the 31-bit question (G3.4)

| case | images | primes the basis needs | coefficient bits | one image (62-bit prime) | images % | CRT % | RR % |
|---|---|---|---|---|---|---|---|
| katsura-9 | 14 | 12.97 + 1 check | 407 | 182 ms | 79 | 5 | 12 |
| reimer-6 | 6 | 4.46 + 1 | 139 | 76 ms | 86 | 2 | 3 |
| eco-11 | 7 | 5.29 + 1 | 165 | 458 ms | 88 | 2 | 2 |
| noon-8 | 3 | 1.54 + 1 | 47 | 607 ms | 77 | 3 | 3 |
| cyclic-7 | 11 | 9.35 + 1 | 293 | 198 ms | 96 | 1 | 1 |

"Needs" is the reconstruction bound of `gf_rr_poly`: 2·max(bits) + 3 over the primitive lifted basis, divided by 63. **The unproven lift uses the minimum number of primes on every case** (⌈needed⌉ + 1). The time is the images, then the reconstruction. RR is retried at every prime and stops at the first element that fails; on katsura-9 that is 384 ms, 12 %. The CRT merge unpacks every exponent of every term per prime, 172 ms.

The cost per prime of the whole `Modulus -> p` call, then of the reduction alone (best of three):

| case | 65521 | 2147483629 (31-bit) | 2^62 + 135 (62-bit) | reduction 31-bit / 62-bit |
|---|---|---|---|---|
| katsura-9 | 0.199 s | 0.201 s | 0.235 s | 24 / 66 ms = 0.37 |
| cyclic-7 | 0.108 | 0.110 | 0.211 | 57 / 161 ms = 0.35 (no dense D kernel at 62 bits) |
| reimer-6 | 0.056 | 0.059 | 0.079 | 19 / 48 ms = 0.40 |
| eco-11 | 0.483 | 0.481 | 0.539 | 47 / 102 ms = 0.46 |
| noon-8 | 0.882 | 0.875 | 0.872 | 27 / 39 ms = 0.69 |

**31-bit primes alone lose.** They need twice the images. The reduction costs 0.35–0.7 of a 62-bit one, but the rest of an image (symbolic preprocessing, products, the final interreduction, the conversions) does not shrink. Whole calls are 1.0–1.9× cheaper per prime, so the total is 1.04–1.9× dearer. They pay only once a replayed trace has removed the symbolic part, and then mainly where the reduction dominates (cyclic, reimer). That is the order G3.4 must take: replay first, then 31-bit primes.

### 9.5 Ranking G3.1–G3.7

Each step is modelled as a factor on the phases it touches. **These are estimates**, not measurements; the factors are stated so they can be checked when the step lands. Each step should be re-profiled when it lands and this table corrected.

| step | phases touched | factor (estimate) | basis of the factor |
|---|---|---|---|
| G3.1 packed monomials | mon. products; reducer search, pairs, assembly | ÷4; ÷2 | 28 ns per product now, against one or two word adds and compares; the probe is already about 1.2 slots |
| G3.2 row reuse (exact (g, u) cache) | mon. products | × (1 − exact share of §9.3) | the census |
| G3.3 p < 2^31 kernel | sparse red., D + echelon (GF(p) only) | ÷2 | delayed 64-bit accumulation plus AVX2 beyond the D block; Q gets it only through G3.4's 31-bit primes |
| G3.4 Q replay + sampled RR + 31-bit | symbolic phases ÷ #images; RR ÷10; CRT ÷2; then 31-bit primes where §9.4's ratios make them pay | — | the symbolic phases are the same at every prime; RR fails element by element now |
| G3.5 small-input / output path | Expr out, Expr in, both conversions ÷4; the failing Q direct attempt removed | ÷4 | 840 ns per output term on katsura-11 (1.25 s / 1.48 M terms), most of it the canonical term sort `gb_canon_row_cmp`; the conversions pass every term through nmod_mpoly, then GBPoly with an `mpq_t` |
| G3.6 GF(2) boolean engine | sparse red., D + echelon; products, pairs | ÷20; ÷4 | 64 coefficients per word |
| G3.7 sparse FGLM | FGLM | ÷5 | — |
| **G3.8 (new) F5's final interreduction by matrix** | final interred. | ÷10 | msolve's "reduce final basis" is one matrix: eco-12 6,502 × 7,526 in 0.08 s, against Mathilda's 1.55 s heap-based `f4_interreduce` |

Each step alone, the geometric-mean speedup by family:

| step | GF(p) large (6) | Q large (5) | small (6) | GF(2) (2) | Lex (3) |
|---|---|---|---|---|---|
| G3.1 packed monomials | **1.30** | 1.25 | 1.18 | 1.11 | 1.07 |
| G3.2 row reuse | 1.13 | 1.08 | 1.03 | 1.00 | 1.01 |
| G3.3 kernel < 2^31 | 1.14 (cyclic-8 1.51) | 1.00 | 1.02 | 1.00 | 1.01 |
| G3.4 Q replay + 31-bit | 1.00 | **2.05** | 1.10 | 1.00 | 1.04 |
| G3.5 output / small-input path | 1.24 (noon-8 1.46) | 1.09 | **1.46** (reimer-4 Q 2.10) | 1.01 | 1.07 |
| G3.6 GF(2) engine | 1.00 | 1.00 | 1.00 | **8.1** | 1.00 |
| G3.7 sparse FGLM | 1.00 | 1.00 | 1.00 | 1.00 | 1.59 (noon-5 2.73) |
| G3.8 final interreduction | 1.12 (eco-12 1.59) | 1.09 (eco-11 1.30) | 1.04 | 1.00 | 1.03 |

Cumulative, in the order G3.8, G3.5, G3.1, G3.2, G3.3, G3.4, G3.6, G3.7. The time in seconds, with the ratio to grobx's default in brackets:

| case | grobx | now | +G3.8 | +G3.5 | +G3.1 | +G3.2 | +G3.3 | +G3.4 | +G3.6/7 |
|---|---|---|---|---|---|---|---|---|---|
| katsura-11 p | 0.797 | 6.45 (8.1) | 6.22 (7.8) | 4.74 (5.9) | 2.89 (3.6) | 2.59 (3.2) | **1.95 (2.4)** | | |
| katsura-10 p | 0.143 | 1.11 (7.7) | 1.05 (7.3) | 0.73 (5.1) | 0.45 (3.1) | 0.41 (2.8) | **0.33 (2.3)** | | |
| eco-12 p | 0.424 | 3.75 (8.8) | 2.36 (5.6) | 1.95 (4.6) | 1.17 (2.8) | 1.05 (2.5) | **0.91 (2.1)** | | |
| cyclic-8 p | 0.730 | 1.87 (2.6) | 1.84 (2.5) | 1.79 (2.4) | 1.48 (2.0) | 1.47 (2.0) | **0.84 (1.1)** | | |
| noon-8 p | 0.117 | 0.93 (7.9) | 0.85 (7.3) | 0.56 (4.8) | 0.35 (3.0) | 0.34 (2.9) | **0.33 (2.8)** | | |
| reimer-6 p | 0.018 | 0.074 (4.1) | 0.072 (4.0) | 0.060 (3.3) | 0.041 (2.3) | 0.039 (2.1) | **0.028 (1.5)** | | |
| katsura-9 Q | 0.425 | 3.25 (7.6) | 3.08 (7.3) | 2.76 (6.5) | 2.09 (4.9) | 2.00 (4.7) | 2.00 | **0.76 (1.8)** | |
| reimer-6 Q | 0.051 | 0.53 (10.5) | 0.52 (10.3) | 0.50 (9.8) | 0.40 (7.9) | 0.39 (7.6) | 0.39 | **0.15 (3.0)** | |
| eco-11 Q | 1.379 | 3.65 (2.6) | 2.81 (2.0) | 2.51 (1.8) | 1.69 (1.2) | 1.60 (1.2) | 1.60 | **0.81 (0.6)** | |
| noon-8 Q | 0.439 | 2.36 (5.4) | 2.14 (4.9) | 1.75 (4.0) | 1.12 (2.6) | 1.10 (2.5) | 1.10 | **0.58 (1.3)** | |
| cyclic-7 Q | 0.438 | 2.27 (5.2) | 2.26 (5.2) | 2.23 (5.1) | 1.98 (4.5) | 1.97 (4.5) | 1.97 | **0.66 (1.5)** | |
| cyclic-5 p | 0.0012 | 0.0006 (0.5) | | 0.0004 (0.3) | | | | | |
| cyclic-5 Q | 0.0021 | 0.0035 (1.7) | | 0.0034 (1.6) | | | | | |
| reimer-4 p | 0.0009 | 0.0015 (1.7) | | 0.0012 (1.4) | 0.0009 (0.9) | | 0.0007 (0.8) | | |
| reimer-4 Q | 0.0017 | 0.0090 (5.3) | | 0.0042 (2.5) | 0.0031 (1.8) | | | **0.0014 (0.8)** | |
| eco-8 p | 0.0022 | 0.0053 (2.4) | 0.0048 (2.2) | 0.0033 (1.5) | 0.0022 (1.0) | | 0.0021 (0.9) | | |
| eco-8 Q | 0.0061 | 0.0207 (3.4) | 0.0193 (3.2) | 0.0108 (1.8) | 0.0077 (1.3) | | | **0.0043 (0.7)** | |
| mq18 | 0.0172 | 0.378 (22) | | 0.371 (22) | 0.333 (19) | | | | **0.034 (2.0)** |
| mq20 | 0.0419 | 1.05 (25) | | 1.04 (25) | 0.944 (23) | | | | **0.081 (1.9)** |
| katsura-7 Q lex | 11.7 | 3.41 (0.3) | | | | | | | 2.99 (0.3) |
| noon-5 Q lex | 0.139 | 0.44 (3.2) | | 0.41 (3.0) | 0.40 (2.9) | | | 0.38 (2.7) | **0.095 (0.7)** |
| eco-8 p lex | 0.0041 | 0.0088 (2.1) | 0.0082 (2.0) | 0.0070 (1.7) | 0.0056 (1.4) | | 0.0054 (1.3) | | **0.0031 (0.8)** |

(An empty cell is unchanged from the cell to its left.)

**The ranking**, by measured share and estimated gain:
1. **G3.4 on Q** (×2 on the large Q grevlex rows). It is the only step that moves the Q column much.
   - Replay first: per image, everything but the elimination and the final interreduction is the same at every prime.
   - Then sampled reconstruction.
   - 31-bit primes last, and only where §9.4 says they pay.
2. **G3.1 packed monomials** (×1.3 on GF(p), ×1.25 on Q). It touches every family. Monomial products are the largest single engine phase on katsura, eco and reimer (19–31 %).
3. **G3.5, widened to the output path** (×1.24 on large GF(p), ×1.46 on small inputs).
   - **Surprise 1.** It is not a small-input problem. Building the output `Expr` and the two conversions on the way out take 30 % of katsura-11 and 42 % of noon-8 mod 65521: 1.25 s and 0.72 s. That is more than the reduction on every F5 family.
   - The failing budgeted direct run over Q is 48 % of reimer-4 and 28 % of eco-8 over Q.
4. **G3.8 (new): the final interreduction after F5 as one matrix.** It is 41 % of eco-12 mod p and 26 % of eco-11 over Q (**surprise 2**). msolve does eco-12's in 0.08 s; Mathilda's heap-based `f4_interreduce` takes 1.55 s. It is cheap to do.
5. **G3.3** pays on cyclic-8 (sparse reduction 58 %, ×1.5) and reimer. It is the step that brings cyclic-8 level with grobx. It matters little on the F5 families, where the reduction is 3–20 %.
6. **G3.2 row reuse** (×1.13 GF(p)). The exact (g, u) cache is cheap and removes 61–68 % of the products on katsura-11 and eco-12. After G3.1 the products are cheaper, so its absolute gain shrinks (+G3.2 column). msolve-style Simplify is a different, larger change, aimed at the F4 families.
7. **G3.6** is ×8 on mq18/mq20 (the reduction is 78–82 %), but it touches only the GF(2) rows.
8. **G3.7** helps Lex only: noon-5 ×2.7, eco-8 mod p ×1.35. On katsura-7 Lex, FGLM is 10 %.

**Still behind grobx after all the steps, by these estimates:**
- the GF(p) F5 rows: katsura-10/11, eco-12 and noon-8 at 2.1–2.8×, reimer-6 at 1.5×;
- over Q: katsura-9 at 1.8×, reimer-6 at 3.0×, cyclic-7 at 1.5× and noon-8 at 1.3×;
- the small inputs within ×1.7 either way;
- mq18/20 at about 2×.

What remains on the F5 rows is the reduction itself (katsura-11's 98.5 M entries against msolve's 50.8 M) and the F5 bookkeeping. Closing that needs shorter reducers, which is a change to the F5 reducer choice and not one of G3.1–G3.7.

### 9.6 Other findings

- **Surprise 3: katsura-7 Lex over Q.** 83 % (2.8 s) goes to the shape route's output quotients `x_i = A_i/B mod H` over Q (`gf_quotients`), not to FGLM (10 %). Mathilda is already 3.4× ahead of grobx on this row, so it is not a G3 item; it is the lever if Lex shape bases ever matter.
- **Reducer search on noon.** 16–19 % (`f5_divisors` over 1338+ elements). Packed divisibility masks (G3.1) are aimed at it.
- **The 62-bit route never uses the dense D kernel** (it needs p < 2^31). The D block of cyclic-7 over Q is 22 % of the call.
- **The prime budget is already tight** (§9.4). Nothing is to be won by stopping the lift earlier.
- **The census on GF(2)**: exact repeats are 2 %. G3.2 does nothing for mq.

### 9.7 G3.5 measured: the output and input paths

The change is described in the changelog of the week of 2026-11-30. The measurements below are one thread and interleaved runs of the old and new binaries, best of three. The machine had a load average of 6–15 from other jobs, so the engine phases are inflated against §9.2. The phases outside the engines are not affected by that.

**Where the output time went** (`sample` on noon-8 mod 65521, before):
- the confirming `expr_orderless_sort`: 7 % of the call, almost all of it `expr_compare` on whole terms;
- freeing the `GBPoly` intermediates: 4 %, two `mpq_t` limbs per term;
- the pre-sort `gb_canon_row_cmp`, `eval_mark_fixed_point` (2.4 %), and the GMP reads of the coefficients.

The estimate in §9.5 put the term sort first. It was the second sort, the confirmation through `expr_compare`, that cost the most.

**What changed:**
- one 64-bit key per term, because the canonical term order is lexicographic on the exponent vector read from the last variable in collation order;
- no confirming sort;
- a single sequential pass reads each term's key and machine coefficient, and the build decodes the exponents from the key;
- one shared fixed-point stamp;
- exact `GBPoly` reservations;
- the engine basis is written straight into the `GBPoly`;
- an expanded input skips Expand.

| case mod 65521 | output before | after | ÷ | GBPoly conversion before | after | input before | after | call before | after | × |
|---|---|---|---|---|---|---|---|---|---|---|
| katsura-11 | 1505 ms | 567 ms | 2.65 | 257 ms | 218 ms | 0.47 ms | 0.15 ms | 8.70 s | 7.79 s | 1.12 |
| katsura-10 | 357 | 148 | 2.42 | 62.5 | 52.9 | 0.41 | 0.13 | 1.51 s | 1.31 s | 1.15 |
| eco-12 | 398 | 153 | 2.60 | 77.1 | 56.3 | 0.33 | 0.10 | 5.31 s | 4.96 s | 1.07 |
| cyclic-8 | 76.8 | 30.9 | 2.48 | 13.4 | 11.4 | 0.22 | 0.06 | 2.71 s | 2.61 s | 1.04 |
| noon-8 | 358 | 142 | 2.51 | 64.5 | 50.5 | 0.30 | 0.08 | 1.25 s | 1.01 s | 1.24 |
| reimer-6 | 15.3 | 6.6 | 2.30 | 2.8 | 2.2 | 0.15 | 0.04 | 87.4 ms | 81.2 ms | 1.08 |

Small inputs, mean ms per call over 200 calls:

| case | before | after | × |
|---|---|---|---|
| cyclic-5 mod p | 0.82 | 0.63 | 1.30 |
| eco-8 mod p | 7.04 | 5.58 | 1.26 |
| reimer-4 mod p | 1.85 | 1.66 | 1.11 |
| katsura-6 mod p | 3.64 | 2.75 | 1.32 |
| noon-5 mod p | 3.93 | 2.84 | 1.39 |
| cyclic-5 mod p, Lex | 1.25 | 1.15 | 1.09 |
| cyclic-5 Q | 14.4 | 14.1 | 1.02 |
| reimer-4 Q | 33.3 | 33.0 | 1.01 |
| eco-8 Q | 305 | 293 | 1.04 |

**Against the estimate.**
- **What remains.** The output phase is now 400 ns per term on katsura-11 (567 ms / 1.48 M), and freeing the `GBPoly`'s `mpq_t` coefficients is still part of it: 130 ns per term measured before the exact reservations. The estimate was ÷4 on "Expr out, Expr in, both conversions"; measured it is ÷2.3–2.7 on the output, ÷3–4 on the input and ÷1.2 on the GBPoly conversion.
- **The conversion between the engine's table and FLINT polynomials is untouched.** It is inside `gb_f4.c`/`gb_f5.c`: 8 % of katsura-11 and 17 % of cyclic-5 mod p.
- **Large GF(p).** The geometric mean is ×1.12 on the six rows, against the ×1.24 estimated. On a loaded machine the engine phases are inflated and the saved milliseconds weigh less: noon-8 saved 0.24 s of 1.25 s.
- **Large rows over Q.** On these rows (`"Certify" -> False`) the output phase falls in the same proportion: noon-8 from 300 to 118 ms of 2.58 s, reimer-6 from 14.6 to 6.0 ms.
- **No regressions.** On the 60 benchmark-272 rows of 10 s or less (best of three, interleaved), every row is between ×0.97 and ×1.39. The rows mod p and over GF(2) that build large bases gain the most.
- **Over Q** nothing moved on the small rows. The budgeted direct run is 95 % of cyclic-5 Q, and removing it was the other half of the G3.5 estimate. It is a routing decision in `gf_basis` (`gb_flint.c`) and was left for G3.4.

**Left out:**
- **A word-coefficient GF(p) output.** Engine words would go straight to Integers, skipping the `GBPoly`'s `mpq_t`. It would remove the remaining `mpq_t` traffic, about 7 % of noon-8 and cyclic-5 mod p. It needs a second result type through every GF(p) route of `gf_basis` (F4/F5, FGLM, the DRL shortcut), so it was left for when those routes are next changed.

### 9.8 G3.4 measured: learn and replay over Q

2026-12-06. Code: `gb_f4_nmod_learn` / `gb_f4_nmod_replay` in `src/poly/gb_f4.c`, the lift in `gf_lift` (`src/poly/gb_flint.c`). `MATHILDA_GB_PROFILE=1` now prints a line for the trace (learned, replayed, missed, its size) and the reconstruction's attempts and sample skips; `=2` prints one line per image (prime, how it was computed, the trace's state).

**What a trace holds.** At the learning prime F4 runs as usual and records, per round: the reducer rows that can matter to a surviving S-row (the structural closure of the surviving rows' columns; on katsura-9 it keeps almost all), each as its element and the column of every term (the multiplier products already done); the S-rows that did not reduce to zero, with the column each led in; the support of each new element after the round's reduced echelon form. Then the minimal basis and every step of the final interreduction: the monomial cancelled, by which output element, and the monomials of that multiple's tail. katsura-9: 9 MB; eco-11: 27 MB; noon-8: 25 MB (cap `MATHILDA_GB_TRACE_MB`, default 1024).

**A replay** builds the same matrices with the new prime's coefficients, each element's coefficients aligned with its learned support (a coefficient that vanishes is stored as 0). There is no pair selection, symbolic preprocessing, monomial product, reducer search or column sort, and no zero row: on katsura-9, 1,710 of F4's 1,974 S-rows reduce to zero and are never built again. Every prediction is checked: each surviving row must lead in its column (phase 1 or phase 2), each input, new element and output element must stay inside its learned support, and each touched monomial of the interreduction must cancel as it did. A failed check returns −1 and the image is computed from scratch. The output is FLINT's packed exponents, copied.

**Why a second prime must confirm the trace.** A replay that passes reproduces the learning prime's leading monomials, because a row that reduced to zero there is never reduced again. A trace learned at an unlucky prime could therefore make every later image look like it. The trace is trusted only once a second prime computed from scratch has the same leading monomials. Until then the first image of each batch is computed from scratch, and a replay of an untrusted or dropped trace is recomputed. When an untrusted trace meets other leading monomials, when the reference is replaced, or after two missed replays, the trace is dropped and learned again. In the lift this costs nothing extra: the first two images come from scratch anyway (below).

**When to learn.** Learning is one F4 run, and on the F5 families F4 is 1.3–2.4× the `Automatic` engine (noon-8 at 31 bits: 1.26 s against 0.6 s; katsura-9: 0.43 s against 0.18 s). It pays only over the images after it. So the first two images come from the `Automatic` engine at 62-bit primes, and a reconstruction is tried. If every element already has one with 16 bits of slack (noon-n: 47-bit coefficients), one more image finishes and nothing is learned. Otherwise the third image learns, and the rest are replays at primes below 2^31. The slack test matters: a random residue reconstructs to some fraction near the bound more often than not, so "every element reconstructed" alone sent short bases down the untraced route.

**31-bit primes.** With replays the per-image cost is the reduction, and §9.4's 0.35–0.7 reduction ratio now applies to almost the whole image. Measured unproven, trace at 31 against trace at 62 bits (best of two, with the trace learned at the first image, before the rule above): katsura-9 2.36 s against 3.20 s, eco-11 2.13 against 3.84, cyclic-7 1.16 against 1.27, reimer-6 0.22 against 0.23, katsura-8 0.38 against 0.46, eco-10 0.32 against 0.40, noon-8 and noon-7 level. Adopted; `MATHILDA_GB_QPRIME_BITS=62` keeps 62-bit replays.

**Reconstruction, element by element.** The lift no longer reconstructs the whole basis at once. Each element keeps its own CRT modulus. Once its reconstruction has agreed with a prime it was not built from, the element is neither merged nor reconstructed again; once every element has, the candidate goes to the certificates (certified) or the input check (unproven). Each element is checked against an unused prime, as the whole candidate was. Before an element is attempted, a sample is reconstructed alone: the last four terms where its attempts failed, and eight terms spread over it. Two costs went with it:
- `gf_rr_poly` rescaled every numerator found so far each time the common denominator grew, which is quadratic in the length. The numerators are now rescaled once, epoch by epoch.
- The CRT merge unpacked every exponent of every term at every prime to compare supports. It now compares FLINT's packed words.

katsura-9 unproven now merges 24 primes instead of 13. Reconstruction is 346 ms (868 full attempts, 1,884 skipped by the sample) against 384 ms before, and CRT 175 ms against 172 ms. Per prime both are about half what they were, which pays for the doubled prime count and no more. Most of what remains is failed attempts that pass the sample and fail at a term outside it (about 190 terms, 1.9 µs a term at 800 bits).

**The direct run (item 4).** With the unproven mode the budgeted fraction-free run over Q is no longer tried first. Mean of 40 calls after 10 warm-up calls, with it and without it: cyclic-5 4.1 / 1.8 ms (the attempt succeeds there and still loses), reimer-4 9.4 / 4.7, eco-8 22.8 / 15.8, noon-5 13.6 / 9.5, katsura-6 17.1 / 12.7, cyclic-6 18.8 / 14.4, noon-4 2.26 / 1.99, katsura-5 7.1 / 2.7, eco-6 3.5 / 1.5, eco-7 9.9 / 4.4. DegLex: cyclic-5 7.9 / 3.5, noon-4 2.2 / 2.2, reimer-4 10.2 / 5.7. Certified, it still wins where it succeeds (cyclic-5 4.1 / 7.4 ms, noon-4 2.2 / 6.9, the certified lift's Hilbert check and verification are fixed costs) and loses 10–20 % elsewhere (reimer-4 28.7 / 23.7, katsura-6 88 / 77), so it stays.

**Results, benchmark 272 Q grevlex, one thread.** Each row is the best of three runs (one past 5 s), each a fresh process. The runs before and after alternate case by case, so they share the machine's load (2–6). grobx is its default mode, from `results/`. Every basis, Q and GF(65521), grevlex and lex, certified and unproven, is identical before and after.

| case | grobx default | unproven before | unproven after | after/before | after/grobx | certified before | certified after | after/before |
|---|---|---|---|---|---|---|---|---|
| cyclic5 | 0.00208 | 0.0084 | 0.0023 | 0.27 | 1.1 | 0.0137 | 0.0165 | 1.20 |
| cyclic6 | 0.00818 | 0.0242 | 0.0229 | 0.95 | 2.8 | 0.159 | 0.155 | 0.98 |
| cyclic7 | 0.438 | 4.29 | 1.59 | 0.37 | 3.6 | 39.7 | 30.9 | 0.78 |
| cyclic8 | 14.6 | 202.6 | 48.1 | 0.24 | 3.3 | (timeout) | — | — |
| katsura6 | 0.0081 | 0.0261 | 0.0158 | 0.61 | 2.0 | 0.125 | 0.118 | 0.94 |
| katsura7 | 0.0147 | 0.106 | 0.0755 | 0.71 | 5.2 | 1.07 | 1.05 | 0.98 |
| katsura8 | 0.068 | 0.58 | 0.375 | 0.65 | 5.5 | 10.2 | 9.33 | 0.91 |
| katsura9 | 0.425 | 3.76 | 2.38 | 0.63 | 5.6 | 107.2 | 97.4 | 0.91 |
| katsura10 | 5.67 | 35.1 | 22.0 | 0.63 | 3.9 | (timeout) | — | — |
| katsura11 | 30.1 | 343.7 | 204.9 | 0.60 | 6.8 | (timeout) | — | — |
| eco8 | 0.00607 | 0.023 | 0.0161 | 0.70 | 2.7 | 0.281 | 0.278 | 0.99 |
| eco9 | 0.022 | 0.0933 | 0.0802 | 0.86 | 3.7 | 2.01 | 2.04 | 1.02 |
| eco10 | 0.227 | 0.405 | 0.381 | 0.94 | 1.7 | 25.8 | 20.0 | 0.77 |
| eco11 | 1.38 | 3.74 | 2.46 | 0.66 | 1.8 | 260.8 | 253.9 | 0.97 |
| eco12 | 4.11 | 41.3 | 26.6 | 0.65 | 6.5 | (timeout) | — | — |
| noon5 | 0.00321 | 0.0137 | 0.0093 | 0.68 | 2.9 | 0.0501 | 0.0497 | 0.99 |
| noon6 | 0.0132 | 0.0557 | 0.0509 | 0.91 | 3.9 | 0.349 | 0.347 | 0.99 |
| noon7 | 0.0662 | 0.359 | 0.358 | 1.00 | 5.4 | 3.24 | 3.27 | 1.01 |
| noon8 | 0.439 | 2.73 | 2.66 | 0.98 | 6.1 | 79.5 | 82.2 | 1.03 |
| reimer4 | 0.0017 | 0.0097 | 0.0047 | 0.48 | 2.8 | 0.0273 | 0.0293 | 1.07 |
| reimer5 | 0.00725 | 0.0328 | 0.0244 | 0.74 | 3.4 | 0.51 | 0.504 | 0.99 |
| reimer6 | 0.0508 | 0.57 | 0.302 | 0.53 | 6.0 | 91.4 | 77.5 | 0.85 |

- **Unproven:** geometric mean after/before 0.63 over the 22 rows; 0.55 (×1.82) over the nine large ones (cyclic-7/8, katsura-9/10/11, eco-11/12, noon-8, reimer-6). Against grobx's default the geometric mean went from 5.6× to 3.5×.
- **Certified:** 0.96. The certificate is most of that time, and it is unchanged.
- **The small certified rows** that read slower (cyclic-5 1.20, reimer-4 1.07) are single calls of 14–30 ms. As the mean of 40 calls they are level: cyclic-5 3.8 / 4.2 ms, reimer-4 27.7 / 27.6 ms; cyclic-5 is answered by the direct run, which this step does not change.
- **GF(65521):** geometric mean 0.98 grevlex, 0.99 lex; no row past 1.11, and katsura-11, the one past 1.10 (a single 7 s run), measured 7.2 / 7.0 s in two more alternations.
- **Lex over Q:** 1.02–1.03, from single calls of 2–60 ms. The shape route has its own images, and the DRL bases the other Lex routes lift are small on these rows. Profiled, katsura-6 and reimer-4 Lex do the same work before and after (same matrices, images and primes). As the mean of 40 calls, the six small Lex rows are within ±7 %, certified and unproven.
- **Against §9.5's estimate.** G3.4 was estimated at ×2.05 on the large Q rows (its own column, on top of G3.1–G3.3). Measured alone: ×1.82 on the nine large unproven rows. The shortfall is katsura and eco. F4 replays only the reduction, so their per-image cost is F4's phase 1 (half of katsura-9's call). F5 builds fewer and shorter rows than F4 on those families, and its images were already cheap. noon-8 is unchanged by design: three 62-bit images settle it, and learning would cost more than it saves.

Phase shares after G3.4 (unproven, one profiled call, % of the call):

| case | ms | images | learned / replayed (ms) | sparse red. | D + echelon | products | final interred. | CRT | RR | Expr out |
|---|---|---|---|---|---|---|---|---|---|---|
| katsura-9 | 2896 | 25 | 586 / 22 × 51 | 52 | 6 | 7 | 2 | 6 | 12 | 3 |
| eco-11 | 3189 | 10 | 870 / 7 × 86 | 37 | 3 | 12 | 18 | 2 | 3 | 4 |
| cyclic-7 | 1117 | 18 | 139 / 15 × 21 | 50 | 21 | 8 | 1 | 2 | 3 | 2 |
| reimer-6 | 374 | 8 | 65 / 5 × 6.5 | 39 | 8 | 19 | 2 | 2 | 3 | 5 |
| noon-8 | 3428 | 3 | — (not learned) | 4 | — | 10 | 10 | 3 | 4 | 12 |

What is left on Q is the reduction itself (G3.1–G3.3 act on it: a replay runs the same kernel), F5's final interreduction on eco (G3.8), and the two images from scratch at 62 bits, which on eco-11 cost as much as the seven replays.

### 9.9 G3.8 measured: the final interreduction as one matrix

2026-12-05. `f4_finish` (`src/poly/gb_f4.c`) is the last step of every GF(p) engine: F4 calls it directly, and F5 (alone or in the hybrid) reaches it through `gb_f4_reduce_nmod`. So F4 had the same slow step, and one change fixes both.

- **The old step** (`f4_interreduce_heap`, still selectable with `MATHILDA_GB_INTERREDUCE=heap` for A/B and the tests). The minimal elements were reduced one at a time in ascending order, each by the earlier, already reduced ones. Every live monomial went through a max-heap (a `gbm_cmp` of up to nv words per level), a divisor search, and, for each term of the chosen reducer, a monomial product interned through the hash table and an `nmod_mul`. Each entry was one product. The products were recomputed for every element that met the same reducer, and the arithmetic was full `nmod` reductions rather than lazy sums.
- **The new step** (`f4_interreduce`).
  - The minimal basis is a Groebner basis with distinct leading monomials, so the reduced element is `LM(g) + NF(tail(g))`, and the normal form is unique whichever reducers produce it.
  - *Symbolic preprocessing.* The columns are the tails' monomials, closed under the reducer rows. Each column that a leading monomial divides gets one pivot row: the element itself when the column is its leading monomial (in a minimal basis nothing else divides it), otherwise `u b` for the shortest such b. The candidates are scanned shortest first, so the first divisor found is the reducer (noon-8 has 1338 elements).
  - *Reduction.* Each element's tail is loaded into a dense accumulator and reduced by `gb_mat_reduce`, the F4 kernel. What is left lies in the columns without a pivot, and only those are read back.
  - The pivot rows never change, so the rows are independent. They run on the `mp_parallel_for` pool, and the result is the same for any thread count.
- **The minimal-basis scan and the sort.** The quadratic divisibility scan now reads the leading monomials, masks and degrees from flat arrays and stops at the first divisor. The ascending sort is now a merge sort; it was an insertion sort.

Matrix sizes (`MATHILDA_GB_PROFILE=2`) mod 65521:

| case | elements | reducer rows | columns | entries |
|---|---|---|---|---|
| eco-12 | 743 | 12,197 | 13,964 | 1.13 M |
| katsura-11 | 1,050 | 1,367 | 4,465 | 1.69 M |
| noon-8 | 1,338 | 7,971 | 15,650 | 0.50 M |

msolve's eco-12 matrix is 6,502 × 7,526. Its pivot columns are half of ours, and both have 1,024 columns without a pivot. The F5 basis that is handed over has longer tails than msolve's F4 basis.

One thread, best of three, heap and matrix alternated run by run on the same binary (the machine had a load average of 6–15 from other jobs, so the absolute times are about 1.2–1.4× those of §9.2). "interred." is the profile's final-interreduction phase in ms; "total" is the whole call in s:

| case | interred. before | after | factor | total before | after | ratio |
|---|---|---|---|---|---|---|
| eco-10 mod p | 19.4 | 3.6 | 5.4 | 0.119 | 0.106 | 0.89 |
| eco-11 mod p | 162 | 21.0 | 7.7 | 0.677 | 0.513 | 0.76 |
| eco-12 mod p | 1843 | 169 | **10.9** | 4.36 | 2.68 | **0.61** |
| katsura-10 mod p | 97.7 | 30.6 | 3.2 | 1.79 | 1.72 | 0.96 |
| katsura-11 mod p | 342 | 99 | 3.4 | 8.97 | 8.71 | 0.97 |
| noon-8 mod p | 94.8 | 56.4 | 1.7 | 1.15 | 1.10 | 0.95 |
| cyclic-8 mod p | 54.8 | 6.7 | 8.2 | 3.45 | 3.28 | 0.95 |
| eco-11 Q unproven | 1196 | 223 | 5.4 | 4.65 | 3.61 | **0.78** |
| katsura-9 Q unproven | 349 | 121 | 2.9 | 7.40 | 7.01 | 0.95 |

- **Against the estimate of §9.5** (÷10 on the phase; eco-12 ×1.59, eco-11 Q ×1.30): eco-12 reached ÷10.9 and ×1.63; eco-11 Q reached ×1.29. On katsura and noon the factor is 2–3, because their interreduction was a smaller and denser share to begin with.
- **What is left in the phase on noon-8.** Of 56 ms, about 65 % is the row reductions with their read-back and about 25 % is symbolic preprocessing. Converting the basis to `nmod_mpoly` and back (`f4_poly_from` and the output loop of `f4_finish`) costs about as much again. That cost is charged to "convert", which belongs to G3.5.
- **No regression.** Over all 38 GF(p) rows of 272 (grevlex, Lex, mq mod 2) and the 29 Q unproven rows, no row is slower by more than the noise of a millisecond-scale run. The worst ratios are 1.09–1.10 on cyclic-5 and reimer-4 Lex mod p (1–3 ms calls). On those calls the phase moved by under 0.02 ms: the matrix's fixed set-up is about 10 µs.
- **Correctness.**
  - The bases are byte-identical (the `InputForm` of the result, hashed) on every row: GF(65521) grevlex and Lex with `Automatic`; `Automatic` on mq12–mq20 mod 2; `"F4"` and `"F5"` on all 22 grevlex rows mod 65521; `"F4"` on mq12–mq18 mod 2 (`"F5"` alone on mq mod 2 does not finish within 900 s with either path, which predates this change); Q certified on the 25 rows under about 30 s; Q unproven on every row but katsura-11 (a 325 s call), including katsura-10, cyclic-8 and eco-12.
  - Differential fuzz: `fuzz_gfp.m` gave 3,564 comparisons (seeds 1–6, F5 and F4 against Buchberger) and `fuzz_dense.m` 1,170 (F5 against F4), with 0 mismatches. `fuzz_q.m` output is identical under the matrix and heap paths.

### 9.10 G3.1 measured: packed monomials

2026-12-06. Code: `src/poly/gb_mons.h`, used by `gb_f4.c` and `gb_f5.c` (the other routes, `gb_flint.c` and `groebnerbasis.c`, never touch the table's exponents).

**The layout.** A monomial is `nw` words of lanes: one lane per variable and one for the total degree, 8 bits wide when the table is created. katsura-11 (12 variables, 13 lanes) takes two words where it took twelve; seven variables or fewer fit one. The lanes are ordered so that comparing the words as unsigned integers is the term order: deglex `[deg, x0, …]`, lex `[x0, …, deg]`, grevlex `[deg, x(n-1), …, x0]` with the comparison reversed after equal degrees. So:
- a product is `nw` word additions, and its hash one addition (the hash stays linear in the exponents, `Σ e_v r_v`);
- a quotient `m / g` is `nw` subtractions (`gbm_div`, which replaces unpack, subtract, re-intern);
- equality is `nw` word compares after the hash;
- `gbm_cmp` is the first differing word (grevlex compares the degree first);
- `gbm_divides` is the existing per-variable threshold mask (§9.6), then `nw` subtractions: each lane is below its top bit, so `(b | G) − a` keeps a lane's guard bit exactly when that lane of `b` is at least `a`'s.

**Widening instead of restarting.** The degree lane bounds every exponent, so one test guards a whole product: would its degree pass the format's largest, 127 or 32767? If so the table is widened in place before the product is formed (`gbm_widen`: 8 → 16 → 64-bit lanes, the 64-bit format being the old one word per exponent). Every entry is repacked. The ids, degrees, masks, hashes and the hash table do not depend on the format, so nothing else changes: the run carries on exactly as if it had started wide. That is simpler and cheaper than restarting the engines (F4, its threads, the learn/replay trace, F5 and the hybrid each hold arrays of ids), and makes "same basis, same messages" hold by construction. A packed vector held outside the table (`GbmVec`: an F5 signature candidate, a reducer's multiplier) records its format and is repacked on its next use. `MATHILDA_GB_PROFILE=1` now prints the lane width, words per monomial and the number of widenings.

**What stayed 64-bit and why.** The exponent vectors handed to and from FLINT (`nmod_mpoly_get_term_exp_ui`, `push_term_ui_ui`), the F4 trace's exponent array (`GbF4Trace.ex`, unpacked once at the end of learning), F4's candidate lcms in `f4_update` and F5's S-pair arithmetic in `f5_add` are plain vectors. F5 now caches each element's leading monomial and signature unpacked (`F5Elt.lx`), so the pair loop reads them as it did before. Each S-pair candidate is packed once, tested against the syzygies with the packed divisibility test, and hashed only if it survives.

**Speed, mod 65521** (benchmark 272 inputs, one thread, best of three, the old and new binaries alternating row by row):

| case | before | after | ratio |
|---|---|---|---|
| katsura-10 | 0.830 s | 0.745 s | 0.90 |
| katsura-11 | 5.17 s | 4.43 s | 0.86 |
| eco-11 | 0.318 s | 0.287 s | 0.90 |
| eco-12 | 1.92 s | 1.68 s | 0.87 |
| cyclic-8 | 1.72 s | 1.63 s | 0.95 |
| noon-8 | 0.645 s | 0.644 s | 1.00 |
| reimer-6 | 0.049 s | 0.044 s | 0.91 |

Over the 33 GF(65521) rows (grevlex and Lex) the geometric mean is 0.957 and the worst row 1.02 (cyclic-5, 0.5 ms). `Method -> "F5"`: eco-12 2.12 → 1.70 s (0.80), katsura-11 5.00 → 4.45 s, cyclic-8 181 → 162 s. `"F4"`: noon-8 1.04 → 0.95 s, eco-12 4.02 → 3.71 s. mq12–mq20 mod 2: 0.94–1.02 (mq18 0.37 → 0.35 s, mq20 1.02 → 0.97 s with `Automatic`, 1.03 → 0.99 s with `"F4"`).

katsura-11 mod 65521, `MATHILDA_GB_PROFILE=1`, the mean of two profiled calls each:

| phase | before | after |
|---|---|---|
| monomial products | 1921 ms (24.8 ns × 77.6 M) | 1252 ms (16.1 ns) |
| sparse reduction | 1180 ms | 1209 ms |
| convert: FLINT ↔ engine | 476 ms | 572 ms |
| polynomials → Expr | 411 ms | 407 ms |
| pairs | 251 ms | 272 ms |
| matrix assembly | 230 ms | 228 ms |
| the call | 5.10 s | 4.49 s |

The table's exponents shrink from 3.15 MB to 0.53 MB (32,818 entries); the mean probe is unchanged at 1.16 slots.

**Over Q** (`"Certify" -> False`) the 33 rows move by 0.97 in the geometric mean and none is slower (eco-12 18.8 → 17.3 s, eco-10 0.28 → 0.26 s, katsura-11 158 → 156 s): since G3.4 most images are replays, which form no products, and the reconstruction does not touch the table. Certified rows are level: single runs, measured while other jobs shared the machine, all within ×0.90–1.06 (katsura-8 7.85 → 7.03 s, cyclic-7 14.2 → 15.0 s, eco-11 224 → 223 s).

**Against §9.5's estimate** (×1.30 on large GF(p)): measured ×1.10 on the six large GF(p) rows. The products phase fell by a third, not ÷4: a product is a hash-table lookup, and the lookup's cache misses, not the exponent arithmetic, are most of its 16 ns. Two phases lost part of the gain:
- **Conversion** (+96 ms on katsura-11, +20 %): every term crossing between the table and FLINT is now packed or unpacked (`f4_poly_from`, the F5 → F4 hand-over of the basis, the output loop of `f4_finish`). Converting FLINT's packed exponents directly, the open conversion item of §9.7, would remove both costs.
- **Pairs** (+8 %): `f4_update` unpacks each active leading monomial for the candidate lcms.
noon-8 gains nothing because its products phase is small (§9.2) and its conversion share is large.

**Correctness.**
- **Benchmark 272**: the `InputForm` of every result, hashed, is identical to the pre-change binary's on 185 rows: GF(65521) grevlex and Lex with `Automatic` (33); `"F4"` and `"F5"` on the 22 grevlex rows mod 65521 (44); mq12–mq20 mod 2 with `Automatic` and `"F4"` (10); Q unproven, grevlex and Lex (33, katsura-11 included); Q certified on every row that finishes, including the slow ones (katsura-9 74 s, eco-10, eco-11 224 s, noon-8 68 s, reimer-6 66 s, cyclic-7) (29; cyclic-8, katsura-10, katsura-11 and eco-12 certified time out in both binaries); Q `{"F4", "Certify" -> False}` and `{"F5", "Certify" -> False}` on the grevlex rows but katsura-10/11, cyclic-8 and eco-12 (36; reimer-5 `"F4"` read 1.16 in its single run and 0.92 in five alternated runs).
- **Differential fuzz**: `fuzz_gfp.m` seeds 1–6, 3,566 comparisons; `fuzz_dense.m` seeds 1–3, 581; 0 mismatches. `fuzz_q.m` seeds 1 and 2 (600 lines each) identical to the old binary.
- **High-degree fuzz** (exponents past 127, past 255 and past 32767 in random terms, F5, F4 and `Automatic` against Buchberger, three orders, four primes): 462 comparisons, 0 mismatches, and every case's result identical to the old binary.
- **Tests** (`groebner_methods_tests`): `test_packed_monomials_widen` feeds a table that starts at 8 bits and one that starts at 64 the same random stream (1–70 variables, three orders, exponents rising past 127 and 32767) and checks the ids, products, quotients, packed vectors held across a widening, the order and divisibility against plain vectors; `test_packed_divisibility_mask` checks the lane-wise divisibility and order with lanes at 0, 1, the format's maximum and one below it, then one past it; `test_packed_monomials_restart` runs 186 `GroebnerBasis` calls whose degrees cross 127 or 32767 (F4, F5, `Automatic`, three orders, two primes and Q) with tables starting at 8 and at 64 bits (`gbm_start_fmt`), and requires identical output and agreement with Buchberger.
- `leaks --atExit` is clean on katsura-7 (F5), cyclic-6 (F4), eco-8 over Q, noon-5 over Q, reimer-4 Lex mod p and two widening systems.

### 9.11 G3.3 measured: the reduction kernel for p < 2^31

2026-12-07. Code: `gb_mat_set_mod`, `gb_mat_reduce`, `gb_mat_tail` (`src/poly/gb_f4.c`, declared in `gb_f4_internal.h`); `gb_dense_addmul` and `gb_sparse_addmul` (`src/poly/gb_dense.c`).

**Where the reduction time went.** cyclic-8 mod 65521 applies 4.5 M pivot rows in phase 1 (and F5's batches), with 1.37 G multiply-adds. Before the change that took 1.10 s, 0.8 ns per update. katsura-11 does 1.51 G multiply-adds over 1.48 M pivot applications. Every update was the borrow step: load, multiply, subtract, compare, conditional add of p², store, all scattered. Of cyclic-8's updates, 81 % land in non-pivot columns, at a density of 37 % over the span they cover. On katsura-11 the figure is 26 %.

**The kernel, by prime.**
- **p < 2^26: delayed reduction.** `acc[c] += (p − x)·pivot`, a multiply-add with no compare (msolve's 17-bit kernel). The bound is exact: an entry below p² takes `dlim = (2^64 − p²)/(p − 1)²` products before it could pass 2^64. When a row has applied `dlim` pivot rows, the entries right of the current column that are ≥ p² are reduced and the count restarts. At p = 65521 `dlim` is 4.3 × 10^9, so this never happens. The scan reduces each column when it reaches it, as before, so every column is in [0, p) when the row is extracted. The rows, leading columns and zero tests are therefore those of the borrow kernel, word for word.
- **Why not up to 2^31.** The normalisation scans the row's window. Between 2^26 and 2^29 (`dlim` 4095 down to 63) that scan can cost more than it saves. The first cut used the delayed kernel from `dlim` ≥ 64 (p < 2^29). At p = 268435399 (`dlim` 255), F5's short rows lost: noon-7 1.22×, reimer-6 1.43×, reimer-5 1.28× against the borrow kernel. The threshold is now 4095 (p < 2^26). Just below 2^31, `dlim` is 3, so the borrow kernel stays.
- **2^26 ≤ p < 2^32:** the borrow kernel, unchanged. **p ≥ 2^32:** two-word lazy sums, unchanged.
- **The D block** (F4 phase 2) follows the same rule. Its dense update is `gb_dense_addmul` (AVX2 `_mm256_mul_epu32` plus add, no compare) in place of `gb_dense_axpy`.

**Dense tails, AVX2 beyond the D block (p < 2^31).** A reducer row lists its pivot-block entries, then its non-pivot entries in ascending columns. Its right end can be stored densely: `gb_mat_tail` picks the split that maximises 4·(entries right of it) − (slots right of it). The ratio 4 is a scattered read-modify-write against a quarter of a four-lane vector update; 2 and 4 measured level, 8 worse. A tail is built when that gain passes 32 slots. The tail is updated by `gb_dense_addmul` (delayed) or `gb_dense_axpy` (borrow), and the sparse head by `gb_sparse_addmul`, which forms eight products in two AVX2 multiplies and scatters the sums. Where tails are built:

| where | applications per row | tails |
|---|---|---|
| F4 rounds, Q replays (reducer rows) | ~100 (cyclic-8) | built |
| F5 batches | ~15 (katsura-11) | not built: sparse phase 943 → 1080–1339 ms with tails |
| final interreduction | — | not built: eco-12 and noon-8 unchanged |

Alone, the tails took cyclic-8's sparse phase from 990 to 856 ms (delayed kernel) and from 1132 to 904 ms at p = 2147483629 (borrow kernel). The AVX2 product step of `gb_sparse_addmul` alone gave 6 %. Rows of 32 entries or fewer keep an inline loop, because a call per short row showed on noon-8.

**Threads.** Phase 1 still runs on `mp_parallel_for`. The tails are built before the workers start and only read by them, and the normalisation count is per row. The kernel test runs F4 at 1 and 4 threads with every setting and gets the same trace and basis.

**Speed** (one thread, best of three, base and new binaries alternated row by row, load average 5–6):

| case mod 65521 | before | after | ratio |
|---|---|---|---|
| cyclic-8 | 1.974 s | 1.507 s | **0.76** |
| cyclic-7 | 0.108 | 0.089 | 0.82 |
| katsura-10 | 0.885 | 0.820 | 0.93 |
| katsura-11 | 5.168 | 4.886 | 0.95 |
| eco-12 | 2.006 | 1.899 | 0.95 |
| noon-8 | 0.741 | 0.730 | 0.98 |
| reimer-6 | 0.053 | 0.049 | 0.93 |
| `"F4"` katsura-11 | 25.78 | 19.10 | 0.74 |
| `"F4"` eco-12 | 3.766 | 3.022 | 0.80 |
| `"F4"` cyclic-8 | 1.958 | 1.560 | 0.80 |
| mq20 mod 2 | 1.124 | 0.965 | 0.86 |
| mq18 mod 2 | 0.396 | 0.349 | 0.88 |

Q, `"Certify" -> False`: cyclic-8 25.9 → 25.0 s, katsura-11 158.7 → 153.3 s, katsura-10 16.2 → 15.9 s, eco-12 17.8 → 17.5 s, cyclic-7 0.72 → 0.70 s, katsura-9 1.77 → 1.81 s, eco-11 1.80 → 1.79 s, noon-8 1.89 → 1.88 s.

Geometric means: GF(65521) `Automatic` 0.970 over 33 rows; `"F4"`/`"F5"` 0.951 over 44 rows; GF(2) 0.934 over 10; Q unproven 0.994 over 33.

**No regression past 10 %.** Some rows measured once read slower:
- noon-7 `"F4"` mod 3 at 1.55, noon-6 mod 7 at 1.27, katsura-7 `"F4"` mod 7 at 1.21, cyclic-8 mod 2 at 1.15;
- certified noon-8 over Q at 1.17, measured while the fuzz shared the machine;
- the 1.07–1.08 F4/F5 rows mod 65521.
Re-measured as the best of five alternated runs (two for the certified rows), every one lies within 0.84–1.06. The worst are reimer-4 `"F4"` (a 0.8 ms call) and noon-6/7/8 `"F4"` mod 65521 at 1.02–1.04: noon's reducer rows are short and get no tails, but each still pays the tail check.

**Phase split** (`MATHILDA_GB_PROFILE=1`, mod 65521, the minimum per phase over alternated calls: three for cyclic-8, two for katsura-11; load average 2.5; phases under 5 ms left out):

| phase (ms) | cyclic-8 before | after | katsura-11 before | after |
|---|---|---|---|---|
| sparse reduction (F4 phase 1; F5) | 1031 | **646** | 1172 | **940** |
| D block echelon (F4 phase 2) | 131 | 104 | — | — |
| round echelon (back-substitution) | 39 | 30 | — | — |
| matrix assembly (the tails are built here) | 16 | 26 | 221 | 219 |
| monomial products | 233 | 226 | 1252 | 1255 |
| pairs | 84 | 84 | 273 | 287 |
| reducer search | 28 | 22 | 94 | 95 |
| convert (both) | 12 | 13 | 723 | 719 |
| polynomials → Expr | 21 | 21 | 413 | 405 |
| final interreduction | — | — | 63 | 57 |
| the call | 1651 | **1224** | 4472 | **4281** |

On cyclic-8 the reduction phases fall from 1201 to 780 ms. Sparse reduction was 62 % of the call and is now 53 %. Building the tails costs 10 ms. On katsura-11 (F5, no tails) the delayed kernel alone takes sparse reduction ÷1.25. It is now 22 % of the call. The products and the conversions are each larger than it.

**Against §9.5's estimate** (÷2 on sparse reduction and D, cyclic-8 ×1.51, GF(p) large ×1.14, Q ×1.00):
- **cyclic-8.** The sparse phase fell ÷1.6, but the call only ×1.31, against ×1.51 estimated. The rest of the call (products, pairs) did not move.
- **F5 families.** katsura, eco and noon gain 2–7 %. Their reduction is a smaller share, their rows are short, and they get no tails.
- **Q.** The estimate assumed the 31-bit replays would use the new kernel. They run just below 2^31, where `dlim` is 3, so only the tails apply. Q's large rows are level (0.96–1.02). Replays at primes below 2^26 would use the delayed kernel, but they need 1.2× the images (26 against 31 bits). The reduction is about half of a replay, so this would at best break even. It was not tried.
- **Per-update cost.** Phase 1 runs at about 0.5 ns per multiply-add with the delayed kernel and tails, against 0.8 ns before, on a loaded machine. That is close to the scatter's load/store limit. What remains on cyclic-8 is the number of updates: msolve's Simplify and G3.2 act on that.

**Correctness.**
- **Benchmark 272.** The `InputForm` of every result, hashed, is identical to the merge base's on:
  - GF(65521) grevlex and Lex, `Automatic` (33);
  - `"F4"` and `"F5"` on the 22 grevlex rows (44; cyclic-8 `"F5"` 164 s);
  - mq12–mq20 mod 2, `Automatic` and `"F4"` (10);
  - Q unproven, grevlex and Lex (33, katsura-11 included);
  - Q certified on every row that finishes (29, eco-11 at 195 s included). cyclic-8, katsura-10/11 and eco-12 certified time out in both binaries and were skipped.
- **Extra primes.** The 22 grevlex rows with `Automatic` and `"F4"` at 2147483629, 7, 3 and 2 (176), Lex at 2147483629 (11), and the same 44 grevlex rows at 67108859 and at 268435399 (88, best of three: the delayed kernel at 67108859 gives cyclic-8 ×1.31 and `"F4"` katsura-11 ×1.32; no row past 1.06 at either prime).
- **Differential fuzz.** `fuzz_gfp.m` seeds 1–6, 3,566 comparisons; `fuzz_dense.m` seeds 1–3 (primes 7, 101, 32003, 2147483629), 581; 0 mismatches. `fuzz_q.m` seeds 1 and 2 (600 lines each) identical to the merge base's output.
- **Tests.** `test_delayed_reduction_kernel` (see the changelog). `groebner_methods_tests`, `groebner_tests`, `groebner_unproven_tests`, `groebner_unproven_stress_tests` and `eliminate_tests` pass.
- **Leaks.** `leaks --atExit` is clean on: cyclic-6 `"F4"` at 65521 and 2147483629; cyclic-6 at 7 and over Q unproven; cyclic-7 `Automatic` and `"F5"`; a `TimeConstrained` abort inside F4; katsura-8 `{"F4", "Certify" -> False}` (trace learned, 14 replays); katsura-8 `"F4"` at 2147483629; reimer-5 at 67108859; at 1 and 4 threads.

### 9.12 G3.2 measured: row reuse

2026-12-07. Code: `GbRowCache` and `gb_rows_*` (`src/poly/gb_f4.c`, declared in `gb_f4_internal.h`); `row_monomials` (F4) and `f5_row_monomials` (F5) use it. New profile counters: pivot rows applied and multiply-adds in `gb_mat_reduce`, rows read back from the cache, rows kept and the memory they hold.

**Simplify first, as planned.** Faugère's Simplify keeps the *reduced* row u'·g' a matrix produced and, when a later reducer u·g has u' | u, uses (u/u')·(reduced row) instead. Under the Faugère–Lachartre split a reducer row is never reduced. So the reduced rows have to be made. Two versions were built and measured, both giving identical bases:
- **F4.** After a round's echelon form, each reducer row was reduced by every pivot of the round (the other reducer rows and the new elements) and kept by (element, multiplier). The next round's symbolic preprocessing used the kept row of the largest divisor u' | u. The trace learner was left alone, since it records rows as multiples of elements.
- **F5.** A reducer row was reduced in its batch by the pivots registered before it. Those are rows of strictly smaller signature, and its own leading column has no pivot, so it keeps its signature u·sig(g) and its leading monomial. The kept row times u/u' has the same signature and leading monomial as u·g and differs from it by rows of smaller signature. It is a valid regular reducer, so the signature criteria are untouched.

Both lose, on every family. Mod 65521, one thread, single profiled runs (reuse off / Simplify), from `MATHILDA_GB_PROFILE=1`:

| case | reducer rows | entries | products | multiply-adds (spent keeping) | time |
|---|---|---|---|---|---|
| katsura-10 (F5) | 36.5k / 33.3k | 19.3M / 20.1M | 14.7M / 6.4M | 196M / 420M (218M) | 0.74 / 1.00 s |
| katsura-11 (F5) | 97.8k / 91.3k | 98.5M / 101.2M | 77.6M / 49.0M | 1506M / 5904M (4387M) | 4.25 / 8.05 s |
| eco-12 (F5) | 179.2k / 133.5k | 37.5M / 50.2M | 25.7M / 11.7M | 358M / 2761M (2389M) | 1.75 / 4.16 s |
| noon-8 (F5) | 107.6k / 59.9k | 2.4M / 2.0M | 2.0M / 1.0M | 3M / 9M (5M) | 0.70 / 0.92 s |
| reimer-6 (F5, then F4) | 10.4k / 8.0k | 1.1M / 1.8M | 1.1M / 1.8M | 14M / 73M (53M) | 0.05 / 0.11 s |
| cyclic-8 (F5, then F4) | 45.1k / 36.8k | 14.3M / 19.9M | 14.3M / 19.9M | 1375M / 6050M (4243M) | 1.34 / 3.94 s |
| `"F4"` katsura-10 | 71.8k / 37.8k | 11.8M / 27.1M | 11.8M / 27.1M | 2559M / 9513M (4853M) | 2.06 / 4.57 s |
| `"F4"` eco-12 | 168.0k / 95.9k | 20.2M / 42.3M | 20.2M / 42.3M | 3275M / 8641M (4198M) | 3.19 / 6.52 s |

Simplify does what it promises to the row count: `"F4"` katsura-10 builds half the reducer rows, and the columns fall by 42 %. It fails for two reasons.
- **Fill-in.** A reduced row holds one entry for every non-pivot column its reduction reached. The kept rows are 1.5–2.5× longer than the u·g they replace. The matrices get *more* entries (`"F4"` katsura-10: 11.8M → 27.1M), so the S-rows' own updates rise as well: `"F4"` katsura-10 2.56G → 4.66G multiply-adds without counting the keeping, and cyclic-8 1.37G → 1.81G.
- **The keeping costs more than a round.** Reducing the reducer rows is the A⁻¹B product the Faugère–Lachartre split exists to avoid. On cyclic-8 it is 4.2G multiply-adds, three times all the S-rows' work. F5 adds the same cost inside its batches.

The kept rows were capped at 512 MB, and katsura-11 reached the cap. F5C's opt-in note (`gb_f5.c`: the reduced lower basis is denser than the elements it replaces) is the same effect. Restricting the reduction to rows seen twice would cut the keeping cost but not the fill-in, which on its own makes the S-rows slower. Simplify is therefore **off on both engines**, and its code was not kept.

A second idea for F5's longer rows also lost. The F5 reducer of a monomial is the one of smallest signature. Instead, among the reducers whose signature is below the batch's smallest S-row signature, F5 could take the *shortest*, as it already does for elements of a lower index. Every such candidate may reduce every S-row of the batch, so it is equally safe. On katsura-10 it doubled the reducer rows (36.5k → 68.0k), because the short candidates are the later elements, whose tails need more reducers. Entries rose 4 % and the time went 0.74 → 0.82 s. It was dropped.

**What shipped: the rows' monomials, kept.** §9.3's census found that most F5 rows are *exact* repeats: the same (element, multiplier) built again by a later batch. Those repeats are 61 % of katsura-11's monomial products and 68 % of eco-12's. Each engine run now keeps every row's monomial ids by (element, multiplier) in a hash table. A row built again reads them back, with no product and no hash lookup per term.
- **What it changes.** Nothing in the matrices: the same rows, columns, entries, pivots, elements and F4 trace, word for word. So it is signature-safe and trace-safe by construction. The trace learner runs with the cache on and records exactly what it recorded before, and the trace has the same size (tested).
- **Storage.**
  - Ids are kept as 32 bits and widened on a hit. Nothing is kept once the table passes 2^32 entries.
  - The cache is capped at 256 MB (`MATHILDA_GB_REUSE_MB`); past the cap it keeps nothing new.
  - katsura-11 keeps 28,928 rows in 116 MB. It is freed with the run, and before the hybrid hands over to F4.
- **F4 keeps a row the second time it is built.** The first build leaves a mark. F4 repeats few rows: cyclic-8 11 % of the products, mq 2 %. Copying every row there cost more than the repeats saved: cyclic-8 `"F4"` 1.30 → 1.37 s, 48 MB. With the mark it keeps 9,776 rows (5 MB). `"F4"` eco-12 still reads back 119,592 rows, against 139,117 without the mark.
- **Switch.** `MATHILDA_GB_REUSE=off` turns the cache off.

**Speed.** One thread. The base binary is the merge base, alternated row by row with the new one. The figures are the best of three, measured while the load average was 2–3.

| case mod 65521 | before | after | ratio | products before → after |
|---|---|---|---|---|
| katsura-10 | 0.719 s | 0.663 s | 0.92 | 14.7M → 6.2M |
| katsura-11 | 4.249 s | 3.792 s | **0.89** | 77.6M → 30.4M |
| eco-11 | 0.286 s | 0.268 s | 0.94 | |
| eco-12 | 1.675 s | 1.542 s | 0.92 | 25.7M → 8.2M |
| noon-8 | 0.665 s | 0.670 s | 1.01 | 2.0M → 1.1M |
| reimer-6 | 0.0433 s | 0.0412 s | 0.95 | 1.1M → 0.7M |
| cyclic-8 | 1.252 s | 1.255 s | 1.00 | 14.3M → 14.1M |
| `"F4"` katsura-10 * | 1.941 s | 1.900 s | 0.98 | 11.8M → 7.3M |
| `"F4"` katsura-11 * (one run) | 17.96 s | 17.54 s | 0.98 | |
| `"F4"` eco-12 * | 3.032 s | 2.917 s | 0.96 | 20.2M → 8.7M |
| `"F4"` reimer-6 * | 0.0414 s | 0.0359 s | 0.87 | |

\* The `"F4"` times are from the first version, which kept F4's rows at their first build: best of three, alternated, at the same load. The products column shows the final version, which keeps them at the second build: `"F4"` katsura-10 forms 7.3M products (5.7M when every row is kept), eco-12 8.7M (6.7M). Single runs at the same load put the two versions level on these rows: katsura-10 1.92 and 1.92 s, eco-12 2.97 and 3.08 s.

- **Geometric means.** GF(65521) `Automatic`: 0.989 over 33 rows (grevlex and Lex). GF(2): 1.003 over 10 rows; mq repeats almost no rows.
- **Where the gain stops.** It is the products phase alone: katsura-11 spends 1.30 s on products before and 0.61 s after. noon-8 gains nothing, because its products are 7 % of the call and its output conversion dominates. cyclic-8 is level: its F4 rounds repeat few rows, and the mark keeps the copying off.
- **Against §9.5's estimate** (×1.13 on large GF(p)): measured ×1.07 over the six rows (katsura-10/11, eco-12, noon-8, reimer-6, cyclic-8). The estimate was made before G3.1, which had already made each product cheaper.

**The other sets were timed under heavy load** (load averages of 20–280 from other jobs on the machine). They are the `"F4"`/`"F5"` rows, the extra primes, Q unproven and Q certified. Single runs there read up to 2–4× either way. Every row that read more than 5 % slower (98 rows) was measured again, alternated, five times where it took under 30 s. Rows still past 10 % were then timed in-process: one `Mathilda` session per binary runs the call 5–30 times after a warm-up, and the session is repeated three times. For each such row, the `MATHILDA_GB_REUSE=off` session of the new binary was run in the same round as a control. The rows checked this way:
- `"F5"` katsura-6, cyclic-5, eco-8 and eco-10;
- `"F4"` eco-9;
- Q unproven katsura-8, noon-5, noon-6, reimer-5, and cyclic-5 Lex;
- `"F4"` cyclic-6, reimer-4 and reimer-6 mod 7;
- eco-6 Lex, eco-11, katsura-8 and reimer-6 at 2147483629;
- eco-10, cyclic-7 and `"F4"` eco-11 mod 2;
- `"F4"` noon-7 at 268435399.

All of them came out level: the three binaries' minimums lie within the spread of the base binary's own sessions.

katsura-8 over Q (unproven) read 1.86 once and was profiled twice per binary. Both binaries build the same matrices (2.15M entries) and learn the same trace (2.7 MB) with 17 images, 14 of them replays. The products fall from 1.71M to 0.94M. The whole call took 1.17 and 1.31 s with the base binary, and 1.36 and 1.25 s with the new one.

katsura-11 over Q (unproven) could not be timed. Under that load the base binary took between 318 and 1349 s and the new one between 388 and 736 s, against 153 s idle. Its first images are F5 and gain as katsura-11 mod p does; the replays form no products.

No row was found more than 10 % slower. A clean re-timing of the Q and extra-prime sets on an idle machine is still owed.

**Matrix sizes against msolve** (mod 65521, msolve 0.11.0 `-t 1 -g 2 -v 2`, its entries rows × columns × density summed over rounds). Mathilda's matrices are unchanged by G3.2. The products column is the monomial products actually formed, before → after.

| case | rows (reducer + to reduce, zero) | entries | pivot rows applied | multiply-adds | products before -> after | rows read back / kept (MB) | msolve rows (zero) | msolve entries | msolve time |
|---|---|---|---|---|---|---|---|---|---|
| katsura10 | 36,543 + 1,024 (0) | 19.3M | 0.37M | 196M | 14.7M -> 6.2M | 20,447 / 11,333 (24) | 70,111 (3,934) | 11.9M | 3.15 s |
| katsura11 | 97,787 + 2,048 (0) | 98.5M | 1.48M | 1506M | 77.6M -> 30.4M | 58,162 / 28,928 (117) | 179,275 (8,807) | 50.8M | 16.56 s |
| eco12 | 179,213 + 1,866 (0) | 37.5M | 3.06M | 358M | 25.7M -> 8.2M | 125,127 / 35,722 (33) | 182,495 (6,236) | 27.1M | 6.41 s |
| noon8 | 107,635 + 1,567 (0) | 2.4M | 0.22M | 3M | 2.0M -> 1.1M | 68,091 / 38,758 (6) | 355,621 (7,886) | 9.3M | 1.56 s |
| reimer6 | 10,413 + 652 (436) | 1.1M | 0.14M | 14M | 1.1M -> 0.7M | 4,895 / 2,329 (1) | 8,616 (444) | 1.0M | 0.07 s |
| cyclic8 | 45,076 + 7,283 (5757) | 14.3M | 4.51M | 1375M | 14.3M -> 14.1M | 4,961 / 10,215 (7) | 46,795 (5,770) | 14.5M | 2.33 s |

- **The repeats are gone, the matrices are not.** The products fall by 58–68 % on katsura and eco and by 45 % on noon-8. cyclic-8's F4 rounds repeat little, so its products fall by 1 %.
- **F5 against msolve.** F5 builds about half of msolve's rows, with no zero reductions. On katsura and eco those rows hold 1.4–1.9× msolve's entries: katsura-11 has 98.5M against 50.8M. On noon-8 they hold a quarter of msolve's entries. The Simplify measurements above rule out one source of the katsura/eco gap: msolve does not reduce its reducer rows either. What separates the two is
  - F5's choice of reducer: the smallest signature, not the shortest element;
  - its 56–73 batches, against msolve's 11–23 rounds.
- **msolve times.** They were measured on the same machine at a load average of 2–3. msolve's linear algebra is included.

**The duplicate S-row check** (from the G3.6 work, which found it once the GF(2) matrices got fast). `f4_round` compared each new S-row against every S-row of the round so far: quadratic in the round's pairs. It now looks the (element, multiplier) up in a small hash table, with the same rows in the same order. On mq20 `"F4"` the "symbolic: other" phase falls from 29–35 ms to 19–25 ms.

**Correctness.**
- **Benchmark 272.** The hashed `InputForm` of every result is identical to the merge base's on all of these:
  - GF(65521) grevlex and Lex, `Automatic` (33);
  - `"F4"` and `"F5"` on the 22 grevlex rows (44);
  - mq12–mq20 mod 2, `Automatic` and `"F4"` (10);
  - the extra primes 2147483629, 268435399, 7, 3 and 2, `Automatic` and `"F4"`, plus Lex at 2147483629 (231);
  - Q unproven, grevlex and Lex (33);
  - Q certified on every row that finishes (29). katsura-9 and eco-11 were run again with a longer timeout, after the base binary timed out under load in the first pass.
- **After the duplicate-check change** the sets were run again with the final binary: GF(65521) (33), GF(2) (10), `"F4"`/`"F5"` (44), the primes 2147483629 and 7 (99), Q unproven without katsura-11 (32), and Q certified without the slow rows (24). All are identical.
- **Differential fuzz.** `fuzz_gfp.m` seeds 1–6, 3,566 comparisons; `fuzz_dense.m` seeds 1–3, 581; 0 mismatches, for both binaries. `fuzz_q.m` seeds 1 and 2 are identical to the merge base's output.
  - Under load averages of 60–200 (other jobs), two `fuzz_q` cases of the final binary hit the script's 20 s `TimeConstrained` and printed `$Aborted`: seed 2, cases 24 and 44, both `CoefficientDomain -> Integers`.
  - Run directly, without the budget, both binaries took 20–33 s on those two cases at that load and gave the same result hash.
- **Tests.** `test_row_reuse` (see the changelog). `groebner_methods_tests`, `groebner_tests`, `groebner_unproven_tests`, `groebner_unproven_stress_tests` and `eliminate_tests` pass. `make check-c99` and `make check-messages` pass.
- **Leaks.** `leaks --atExit` reports 0 leaks at 1 and 4 threads, with the cache at its default cap and at 1 MB, on:
  - cyclic-6 `"F4"` at 65521 and 2147483629, at 7 and over Q unproven;
  - cyclic-7 `Automatic` (F5, then F4) and `"F5"`;
  - `TimeConstrained` aborts inside F4 and F5;
  - katsura-8 `{"F4", "Certify" -> False}` (trace learned, replays);
  - katsura-8 `"F4"` at 2147483629;
  - reimer-5 at 67108859;
  - katsura-7 `"F5"`, `"F4"`, Q unproven and Lex mod 32003.

### 9.13 G3.6 measured: the GF(2) engine

2026-12-07. Code: `src/poly/gb_gf2.c` / `gb_gf2.h` (new). Two hooks in `src/poly/gb_f4.c`: `f4_round_gf2` takes a round's linear algebra at p = 2, and `f4_run` calls the boolean engine first.

**Layer 1: bit rows.** At p = 2 a coefficient is a bit. Each row of an F4 matrix becomes a dense bitset over the round's columns, and a row update is an XOR of whole words (the same loop built for AVX2 where the CPU has it, with gb_dense.c's dispatch).
- **Phase 1**, the S-rows by the pivot block, uses the Method of Four Russians. The pivot columns are taken k at a time, k ≈ log2(rows) − 1 and at most 8. The k reducer rows of a chunk are first reduced among themselves to the identity on the chunk. Their 2^k sums are tabulated in Gray-code order, one XOR per entry. Each S-row is then cleared on the chunk by a single XOR with the entry its k bits select. A chunk that few S-rows reach is done row by row instead.
- **Phase 2**, the D block, gets M4RI Gaussian elimination. A sweep finds up to k pivots, reducing each candidate row lazily by the sweep's earlier pivots. The pivots are reduced among themselves, and every other row, above and below, takes one table XOR.
- **Result.** The output is the reduced echelon form of the remainders' span, which is unique. So the new elements are the word kernels', for every input at p = 2. A matrix whose bit rows would pass `MATHILDA_GB_GF2_MB` (default 1024 MB) keeps the word kernels.

**Layer 2: the boolean engine.** It runs when every variable the input uses has its field equation x² + x among the inputs, in any spelling mod 2, and there are at most 64 variables. The ideal then contains the field equations, so F4 can run in GF(2)[x]/(x_i² + x_i).
- **Representation.** A monomial is a 64-bit set of variables and a product is an OR. Up to 22 variables the monomial table is direct-addressed, a single load per product.
- **Pairs.** The pairs (g, h) go through Gebauer–Möller as in gb_f4.c. Each element g also gets a field pair (g, x_v² + x_v) for each v in LM(g); its row is x_v · g, at selection degree deg LM(g) + 1, which is the full ring's lcm. A square-free lcm is never a multiple of x_v², so the field equations never enter the chain criterion, and the field pairs are all kept.
- **Output.** The reduced boolean basis together with x_v² + x_v for each used variable that is not itself a leading monomial. This is the reduced basis of the ideal, term for term: a square-free leading monomial divides x_v² only through x_v or 1.
- **Why it is sound.** A boolean Gröbner basis with the field equations is a Gröbner basis in the full ring for any order, because x² > x always (Brickenstein).
- **Where it runs.** On mq rows `Automatic` goes to F4 (overdetermined since G1) and so takes the boolean engine; so does `"F4"`. `"F5"` is unchanged. Where m ≤ n, `Automatic` takes the F5 hybrid, which the engine does not touch.
- **Switches.** `MATHILDA_GB_GF2=off` turns both layers off; `=matrix` keeps layer 1 and the general monomials.

**Speed.** Benchmark 272's mq rows (grevlex, mod 2), one thread. Each process times three calls after a warm-up; base and new binaries were alternated per case and method, three rounds. The machine was loaded (load average 23–40, other agents' builds), so the absolute times are about 3× those of a quiet machine. The base's mq20 ran 2.96 s here against 0.965 s in §9.11. The ratios come from alternated runs.

| case | grobx | base `Automatic` | new `Automatic` | ratio | base `"F4"` | new `"F4"` | ratio |
|---|---|---|---|---|---|---|---|
| mq12 | 0.0014 | 0.0109 | 0.0050 | ×2.2 | 0.0124 | 0.0050 | ×2.5 |
| mq14 | 0.0034 | 0.0352 | 0.0143 | ×2.5 | 0.0368 | 0.0120 | ×3.1 |
| mq16 | 0.0088 | 0.294 | 0.049 | ×6.0 | 0.309 | 0.049 | ×6.3 |
| mq18 | 0.0172 | 1.064 | 0.101 | ×10.5 | 0.930 | 0.104 | ×8.9 |
| mq20 | 0.0419 | 2.963 | 0.252 | ×11.8 | 3.038 | 0.254 | ×11.9 |

On a quiet machine that puts mq20 near 0.08 s, about 2× grobx (§9.5 estimated 0.081 s), and mq18 near 0.035 s. mq12/14 are dominated by fixed costs: parsing, conversion, and the field-equation scan.

**Phase split, mq20** (`MATHILDA_GB_PROFILE=1`, one loaded run of each, in ms):

| phase | base | new |
|---|---|---|
| sparse reduction (phase 1) | 3000 | 118 |
| D block (phase 2) | 853 | 45 |
| pairs | 383 | 60 |
| monomial products | 212 | 63 |
| call | 4610 | 358 |

The reduction falls ÷24 and is now 46 % of the call. The products (1.9 M) and the pair update are each about a sixth. In the boolean engine 7,202 of 8,332 S-rows reduce to zero, most of them field-pair rows; the full-ring F4 had 4,592 of 5,722.

**Three hot spots behind the matrix**, found with `sample` after the first cut (2.06 → 0.18 s):
- The duplicate-half check scanned every S-row for each pair half, quadratic in the round. That pattern is taken from `f4_round`, which still has it. It is now a hash set.
- The Gebauer–Möller candidates were sorted with `qsort`. They are now a counting sort on the degree, plus a hash of the coprime candidates' lcms for the product criterion; the survivors and their order are those of gb_f4.c.
- `__builtin_popcountll` was a libgcc call, because the build is baseline x86-64. A SWAR count is used unless `__POPCNT__` is defined.

**The general rows mod 2 got faster too** (layer 1 only; 22 grevlex families, one alternated measurement each, every basis identical): cyclic-8 ×1.7–1.9, cyclic-7 ×1.8, eco-12 `"F4"` 5.12 → 2.04 s, eco-12 `Automatic` 9.29 → 6.36 s, eco-9/10/11 `"F4"` ×1.6–1.8. The katsura/noon/reimer rows mod 2 take 0.1–0.6 ms. Re-measured as 400-call loops, best of five, alternated twice, they lie within ±6 % in both directions (noon5 `"F4"` 164/179 µs then 180/169 µs).

**Correctness.**
- **Benchmark 272.** mq12–mq20 in grevlex and Lex, with `Automatic` and `"F4"`: 20 rows, the `InputForm` hash identical to the merge base's. `"F5"` times out at 20 s on every mq row in both binaries; that path is unchanged.
- **The 22 grevlex families at p = 2**, `Automatic` and `"F4"`: 44 rows identical.
- **Other primes** (3, 7, 65521, 2147483629: cyclic-6, katsura-7, eco-9, noon-6, reimer-5, `Automatic` and `"F4"`, 40 rows) and **over Q** (8 families in grevlex and Lex, certified and unproven, 32 rows): identical.
- **Differential fuzz** (`fuzz_gf2.m`, against `"Buchberger"` in the same binary). Seeds 1–6, 500 systems each, 5,876 comparisons:
  - kinds: general sparse systems; boolean systems with every field equation in five spellings and powers in the other inputs; boolean systems with field equations missing; 20–64-variable boolean systems.
  - 0 wrong bases.
  - 4 comparisons are `$Aborted`: F4 timed out at 20 s on two Lex systems. Both time out at 120 s in the base binary as well.
  - Seed 1 per-case hashes against the base: the only differences are a case the base timed out on (it finished in the new binary and matches Buchberger) and a case skipped because Buchberger timed out.
- **Tests.** `groebner_gf2_tests` (new) checks:
  - the kernel against a byte-matrix elimination on 360 random matrices (widths 1–700 across word boundaries, every table size, normal-form mode, duplicate columns, dependent rows) and the size cap;
  - off / matrix / on giving identical bases, with the path asserted through run counters, in every order and with `"F4"`;
  - the soundness gate (a missing or misshaped field equation, an unused variable, 64 against 65 variables);
  - Buchberger agreement;
  - 1 and 4 threads;
  - TimeConstrained aborts inside both layers holding nothing.
  `groebner_methods_tests`, `groebner_tests`, `groebner_unproven_tests` and `eliminate_tests` pass. `leaks --atExit` is clean at 1 and 4 threads on mq16 (boolean, Lex), a missing-field-equation `"F4"` run, both aborts, and the unit ideal.

**Trade-offs and what is left.**
- **Field pairs.** The boolean engine keeps every field pair, and most of them reduce to zero. A pair whose element has a linear leading term x_v (with x_v free of the tail) provably reduces to zero, and PolyBoRi-style criteria could cut more. That is the next lever on mq.
- **Phase 2's pivot search** tests a bit per remaining row per column, O(rows × columns) per matrix. That is negligible on every 272 row, but would show on a very wide, nearly empty D block.
- **Memory.** Layer 1 is dense: its memory is rows × columns / 8 bytes per matrix. It is capped and falls back to the word kernels.
- **Threads.** The bit-matrix phases are serial, whereas F4's word kernel runs phase 1 on worker threads. At p = 2 the bit kernel at one thread already beats the threaded word kernel's work by an order of magnitude, so this was not pursued.

### 9.14 G3.7 measured: sparse FGLM in shape position

2026-12-07. Code: `src/poly/gb_fglm_sparse.c` (the kernel, `gb_fglm_sparse_shape`), and in `src/poly/gb_flint.c` the hook `gf_fglm_mod_drl`, the on-demand border normal forms (`GfBorder`: `gfb_need`, `gfb_all`), `gf_fglm_sparse_try` and `gf_matvec`. Switch: `MATHILDA_GB_SPARSEFGLM=off`.

**What it computes.** In shape position the reduced Lex basis is h(w), x_i − g_i(w), w the last variable, deg h = D. Following Faugère and Mou, everything comes from one scalar sequence a_j = r · T^j e_1, where T is the multiplication by w on the D standard monomials of the DRL basis, e_1 the class of 1 and r a pseudo-random vector (seeded by p, so runs are reproducible).
- **h** is the minimal polynomial of the sequence: Berlekamp–Massey, run incrementally on a_0 … a_{2D−1}.
- **g_i** = N_i · N_0^{−1} mod h. N_0 and N_i are the numerators of the generating series of a_j and of b_ij = r · T^j NF(x_i): the top D coefficients of h(z) Σ_{j<D} s_j z^{D−1−j}. The identity N_i = g_i N_0 mod h follows from (g_i(z) − g_i(w))/(z − w) · h(w) = 0 in the quotient.
- **The cost.** Each step is u ← T^t u. Most columns of T are shifts (NF(w b) is another standard monomial) and cost one copy; only the dense columns cost a dot product. 2D steps of O(D + nd·D), against the dense FGLM's matrix product and elimination per monomial, O(n D^3) in all. katsura-7 has 43 dense columns of 128, katsura-8 86 of 256, eco-9 81 of 128.
- **Dot products.** For p < 2^32 the vectors and the dense columns are held as 32-bit residues. Each 64-bit product is split into its two halves, summed separately, and reduced once. The loop vectorises. Above 2^32 (the 62-bit primes of the Q routes) products are summed exactly in three words.

**Why it is exact.** The sequence's minimal polynomial divides that of e_1 under T, whose degree is at most D. So when Berlekamp–Massey returns degree D, it is that minimal polynomial: 1, w, …, w^{D−1} are a basis of the quotient, which is shape position. Then N_0 is a unit mod h, and h, g_i are the unique reduced Lex basis mod p. The kernel returns this as the `GfFglm` the dense run produces: staircase 1 … w^{D−1}, relations w^D, x_{n−2}, …, x_0, in the order the dense run meets them. When the degree is below D (not shape position, or an unlucky r), the path declines and the dense FGLM runs. The answer therefore never depends on r. Only whether the fast path was taken does.

**Where it is used.** Every FGLM from a DRL basis mod p goes through `gf_fglm_mod_drl`:
- Lex under `Modulus` (`gf_lex_mod_fglm`);
- the shape route over Q, one image per prime (`gf_shape_image`). The Krylov test that screened non-shape ideals runs only when the sparse path declines;
- the multimodular Lex lift over Q, one image per prime (`gf_lex_image`), certified and unproven.

The exact-Q FGLM (`gf_fglm`) and the numeric one (`gf_fglm_inexact`) reduce fmpz matrices per prime and are unchanged.

**Q: the same path at every prime.** The per-prime image is the reduced Lex basis mod p, so it does not depend on which path computed it. A prime where the sparse path declines gets the dense image, which is the same object. No new bad primes, no relearning, and the certificates (b), (c) and (c′) see the same candidates as before. The kernel runs inside `mp_parallel_for` workers (the lift's images). Its state is the environment switch, read per call, and two test counters bumped atomically.

**The non-shape cost, and what keeps it small.**
- **The early stop.** For a sequence of complexity D, Berlekamp–Massey's length profile stays within a few terms of N/2. A gap of 2k terms has probability about p^{−k}. When N − 2L reaches a gap chosen for p^{−gap/2} < 2^{−48} (8 terms at 65521, 20 just above 32), the complexity is almost surely below D. The sequence stops there. A non-shape ideal costs about 2 deg(h) steps, not 2D: noon-5 mod p, D = 233, 90 steps; cyclic-6, D = 156, 104 steps; cyclic-5 38. A wrong stop could only cost speed.
- **Border normal forms on demand.** The multiplication matrices were built by the border recursion, the normal forms of every border monomial (all n matrices). The sparse path needs only the columns of T and NF(x_i). `gfb_need` computes those with what they depend on (an explicit stack, every dependency a smaller monomial). On katsura-8 mod p the recursion fell from 29.7 ms for the whole border (1,074 monomials) to under 10 ms. When the path declines, `gfb_all` finishes the rest, and nothing is computed twice.
- **The dense run on sparse matrices.** The dense FGLM no longer forms the n D × D matrices. A column is a shift or a border normal form, and the matrix product skips the shifts (`gf_matvec`). That saves the n D^2 words and their fill. noon-5 mod p's FGLM fell by about 20 %, so the non-shape rows gain too. The elimination against the accepted rows is unchanged and is now most of the dense run.
- **One decline per call over Q.** When the shape route finds the ideal not in shape position mod p, it sets a hint, and the call's later images (the multimodular Lex lift, 8 to 40 primes) skip the sparse path. The hint is written only in serial code (`gf_basis` clears it, `gf_lex_shape` sets it) and read by the image workers. Like the early stop it can only cost speed.
- **Tiny fields.** Below p = 32 the path is not tried. Over GF(7) and GF(3) the sequence's minimal polynomial is short too often. An unlucky r has probability about (factors of h of small degree)/p, and shape position itself fails when two of the D points share a last coordinate: katsura-8 mod 7 (D 228, h of degree 225), eco-8 mod 3 and 7. The decline then comes only after the full 2D terms, at about half the cost of a dense run (katsura-8 mod 7 measured once at 0.146 → 0.190 s before the cut).

**FGLM phase** (`MATHILDA_GB_PROFILE=1`, the minimum over two alternated runs of two calls; the machine was shared, load average 20–100, so the milliseconds are about twice a quiet machine's and only the ratios carry over):

| case | FGLM before | after | ratio | dense columns of T |
|---|---|---|---|---|
| katsura-7 mod 65521 | 36.6 ms | 3.6 ms | **÷10** | 43 of 128 |
| katsura-8 mod 65521 | 267 | 27.5 | **÷9.7** | 86 of 256 |
| eco-8 mod 65521 | 5.5 | 1.2 | ÷4.6 | 39 of 64 |
| eco-9 mod 65521 | 40.2 | 10.0 | ÷4.0 | 81 of 128 |
| noon-5 mod 65521 (not shape) | 61.2 | 49.9 | ÷1.2 | 80 of 233 |
| cyclic-6 mod 65521 (not shape) | 7.1 | 7.2 | 1.0 | 26 of 156 |
| eco-8 over Q, unproven (7 images) | 65.6 | 19.2 | ÷3.4 | |
| katsura-6 over Q, unproven | 83.1 | 16.1 | ÷5.2 | |
| noon-5 over Q, unproven (40 images, not shape) | 1349 | 1007 | ÷1.34 | |

**Speed** (one thread, `MATHILDA_MP_THREADS=1`; best of five processes of five calls for the GF(p) rows, best of four processes of two calls over Q; merge base and new binary alternated row by row; load average 20–100 from two other agents' builds, so absolute times are 2–3× those of `results/tables.md`). Ratio new/old in brackets.

| case | 65521 old | new | 2147483629 old | new | 7 old | new | 3 old | new | Q old | new | Q unproven old | new |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cyclic-5 | 0.0018 | 0.0021 (1.14*) | 0.0022 | 0.0022 (0.99) | 0.0020 | 0.0018 (0.92) | 0.0015 | 0.0016 (1.05) | 0.0394 | 0.0389 (0.99) | 0.0201 | 0.0211 (1.05) |
| cyclic-6 | 0.0161 | 0.0131 (0.81) | 0.0157 | 0.0146 (0.93) | 0.0136 | 0.0131 (0.96) | 0.0196 | 0.0197 (1.01) | 0.555 | 0.556 (1.00) | 0.239 | 0.221 (0.92) |
| katsura-5 | 0.0021 | 0.0016 (0.73) | 0.0021 | 0.0016 (0.77) | 0.0023 | 0.0022 (0.95) | 0.0013 | 0.0013 (1.01) | 0.0584 | 0.0557 (0.95) | 0.0514 | 0.0483 (0.94) |
| katsura-6 | 0.0086 | 0.0047 (0.55) | 0.0079 | 0.0047 (0.59) | 0.0091 | 0.0084 (0.92) | 0.0047 | 0.0047 (0.98) | 0.796 | 0.717 (0.90) | 0.701 | 0.680 (0.97) |
| katsura-7 | 0.0524 | **0.0186 (0.36)** | 0.0532 | 0.0227 (0.43) | 0.0120 | 0.0109 (0.91) | 0.0265 | 0.0261 (0.98) | 11.74 | 10.83 (0.92) | 11.34 | 10.88 (0.96) |
| eco-6 | 0.0011 | 0.0008 (0.71) | 0.0012 | 0.0010 (0.88) | 0.0011 | 0.0010 (0.93) | 0.0011 | 0.0010 (0.96) | 0.0438 | 0.0412 (0.94) | 0.0048 | 0.0044 (0.92) |
| eco-7 | 0.0032 | 0.0025 (0.77) | 0.0031 | 0.0026 (0.83) | 0.0029 | 0.0028 (0.96) | 0.0018 | 0.0018 (1.02) | 0.225 | 0.205 (0.91) | 0.0307 | 0.0260 (0.85) |
| eco-8 | 0.0259 | **0.0093 (0.36)** | 0.0133 | 0.0123 (0.92) | 0.0062 | 0.0062 (1.01) | 0.0150 | 0.0110 (0.73) | 1.710 | 1.507 (0.88) | 0.327 | 0.275 (0.84) |
| noon-4 | 0.0023 | 0.0029 (1.25*) | 0.0031 | 0.0030 (0.96) | 0.0028 | 0.0024 (0.85) | 0.0015 | 0.0014 (0.98) | 0.124 | 0.115 (0.93) | 0.0774 | 0.0715 (0.92) |
| noon-5 | 0.0665 | 0.0550 (0.83) | 0.0697 | 0.0557 (0.80) | 0.0502 | 0.0339 (0.68) | 0.0065 | 0.0062 (0.96) | 2.695 | 2.253 (0.84) | 1.533 | 1.257 (0.82) |
| reimer-4 | 0.0030 | 0.0029 (0.98) | 0.0029 | 0.0029 (0.99) | 0.0028 | 0.0027 (0.97) | 0.0037 | 0.0037 (1.02) | 0.122 | 0.123 (1.00) | 0.0597 | 0.0670 (1.12*) |

Geometric means new/old: 65521 0.72, 2147483629 0.80, 7 0.91, 3 0.97, Q 0.93, Q unproven 0.93.

\* The three rows past 1.10 are 2–60 ms calls whose best-of-five is noise-bound. Re-measured inside one process (the minimum and median of 300 calls, 40 for reimer-4, old and new alternated three times), each is level or faster: cyclic-5 mod 65521 min 1.88/1.89/1.93 ms old against 1.52/1.98/1.98 new, medians 2.17–2.21 against 2.15–2.18; noon-4 mod 65521 min 2.94–3.10 against 2.60–2.89, medians 3.48–3.55 against 3.18–3.22; reimer-4 unproven min 54.1–58.7 against 54.5–56.4, medians 64.1–65.7 against 63.5–65.3. The same check on cyclic-5 unproven and katsura-5 mod 7 is level too.

**Against grobx** (grobx's times are from `results/tables.md`, on a quiet machine; Mathilda's quiet-machine time is estimated as its `tables.md` time × the ratio above):

| case | grobx GF(p) | Mathilda before | est. after | after/grobx | grobx Q | Mathilda Q before | est. after | after/grobx |
|---|---|---|---|---|---|---|---|---|
| katsura-7 | 0.0132 | 0.0273 | 0.0098 | 0.7 | 11.7 | 4.83 | 4.44 | 0.4 |
| eco-8 | 0.0041 | 0.0077 | 0.0028 | 0.7 | 0.0503 | 0.611 | 0.538 | 10.7 |
| katsura-6 | 0.0021 | 0.0040 | 0.0022 | 1.05 | 0.432 | 0.213 | 0.192 | 0.4 |
| eco-7 | 0.0017 | 0.0023 | 0.0018 | 1.06 | 0.0092 | 0.0887 | 0.081 | 8.8 |
| noon-5 | 0.0070 | 0.0206 | 0.0171 | 2.4 | 0.139 | 0.748 | 0.628 | 4.5 |

**Against §9.5's estimate** (G3.7: FGLM ÷5; noon-5 ×2.7, eco-8 mod p ×1.35):
- **eco-8 mod p** ×2.8, beyond the estimate: FGLM ÷4.6, and FGLM was a larger share of the call than §9.2 measured.
- **noon-5 is not in shape position**, so the shape path cannot help it. Its Lex basis has 15 elements (D = 233, the minimal polynomial of the last variable has degree 41 mod p). It gains ×1.2 mod p and ×1.2 over Q from the sparse matrix products in the dense run, not ×2.7. The §9.5 estimate assumed the FGLM share would fall ÷5 on every Lex row.
- **katsura-7 over Q** ×1.08. Its FGLM was 10 %, and 83 % is the shape route's output quotients (`gf_quotients`, §9.6), which this step does not touch. The Lex rows over Q are now limited by the quotients (katsura, eco) and, for the non-shape rows, by the dense FGLM's elimination.
- **cyclic-5/6, reimer-4 and noon-4 are not in shape position either**, and are level.

**Correctness.**
- **Benchmark 272, every Lex row.** The `InputForm` of the basis, hashed, is identical to the merge base's for all 11 Lex rows at 65521, 2147483629, 7 and 3, and over Q certified and unproven (66 rows, in the timing runs above). An earlier build matched the same rows plus katsura-8, eco-9, noon-6 and reimer-5 at all six (90 rows; katsura-8 over Q, certified and unproven, times out at 300 s in both binaries, so 88 were compared).
- **Elimination and solving.** 34 calls identical to the merge base: `Eliminate` (over Q and mod 65521), `GroebnerBasis` with elimination variables (mod 65521 and 7), reversed variable orders, `CoefficientDomain -> InexactNumbers`, `Solve`, `NSolve`, `Reduce`, `Solve` mod 13, a positive-dimensional ideal, the solutions-at-infinity input under `Method -> "F4"` (certified and unproven), a double root over Q and mod 3. The sparse path ran 147 times during these.
- **Differential fuzz, new** (`tools/fuzz.py` in the session scratchpad): random zero-dimensional systems, each at Q, Q unproven, 65521, 2147483629, 7 and 3. Kinds: dense random (shape), triangular sets with a squared coordinate (not shape), a double root (non-radical), points sharing the last coordinate (non-generic last variable), positive-dimensional; each scrambled by a unimodular polynomial combination. 3,750 systems, 22,500 calls, against the merge base's output: 0 mismatches with the final binary (and with each intermediate build). An earlier build with a trace counted 22,148 sparse hits and 1,178 declines over the first 2,400 systems.
- **The repository's fuzz.** `fuzz_gfp.m` seeds 1–6 (3,562 comparisons) and `fuzz_dense.m` seeds 1–3 (578): 0 mismatches. `fuzz_q.m` seeds 1–3 (1,800 lines) identical to the merge base's output except one `CoefficientDomain -> Integers` call that the merge base timed out at 20 s under load; with 160 s both give the same basis.
- **Tests.** `groebner_fglm_tests` (new), `groebner_methods_tests`, `groebner_tests`, `groebner_unproven_tests` and `eliminate_tests` pass. `make check-c99` and `make check-messages` pass.
- **Leaks.** `leaks --atExit` is clean on katsura-6 mod 65521 and over Q unproven, a `TimeConstrained` abort inside katsura-6 mod p, noon-4 mod 7 and over Q, the solutions-at-infinity input under `"F4"`, and `Solve`.
