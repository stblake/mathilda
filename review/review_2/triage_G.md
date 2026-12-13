# Triage G: test regressions, consistency audits, exact linear algebra speed

Agent G's items from the 2026-12-11 bug report (written against v0.7081), triaged on main
v0.7138 (672db8ccf). Commit hashes are on the agent's branch. Timings were taken while the
machine's load average was 30-300 on 16 cores, so absolute wall times are inflated. Speed
claims rest on A/B runs in the same process, or on CPU `Timing`.

| id | status | evidence / reason | commit |
|---|---|---|---|
| §6 solve_corpus_tests (T-log-lin-cancel, T-log-quad6, T-log-coeff3, T-log-expconst) | FIXED | **Root cause:** the JIT (since v0.7005) compiled user rules with exact constants into machine arithmetic. From the second call, `g[k_] := k/1000` returned `0.002`, `k I` returned `0. + 2. I`, `k Pi` a machine number, and `1/2` returned `0.5`. The corpus's sample-point generator went inexact, so its 1e-20 zero test saw round-off. **This is a general silent wrong answer, not specific to the corpus.** All four cases now PASS, and `solve_corpus_tests` passes. | 56f5712b3 |
| §6 dsolve_corpus_2_2_35_tests (2 non-PASS vs 1) | FIXED | The new non-PASS is 2.2.35-3401. It went from about 5 s of CPU to 50-90 s, so it was UNEVAL under the 8 s budget. **Bisected** between tags to v0.7078 `ce1c5e63c` (GeneralisedGunther in the Integrate cascade). Gunther spells the Kovacic log integral as `Sqrt[5] ArcTanh[...]`, and the resulting `Exp[ArcTanh]` basis made the variation-of-parameters integrals spin. Kovacic now rewrites an ArcTanh/ArcCoth antiderivative with `TrigToExp` (an identity) before exponentiating. Result: 6.2 s and PASS, where unpatched v0.7138 gives UNEVAL. 3481 is the documented baseline case. | 4a62ba197 |
| §6 mathar_indefinite_corpus_tests (1 NONNUMERIC) | FIXED (checker) | The case is M10998. Its answer is correct, and its derivative equals the integrand for a != b. The checker differentiated first and substituted a = b afterwards, which gave a removable 0/0 from `SinIntegral[(b - a) x]`. It now substitutes the instance first. Result: NONNUMERIC 0, CORRECT 90 -> 91, baseline unchanged, `mathar_definite_corpus_tests` still passes. | 938e5e026 |
| §6 roach_corpus_tests (R08-03) | NOT FIXED (real slowdown, predates v0.7051) | Two cases are lost: R08-03 and I97-03, both TIMEOUTs of the 30 s child alarm. Both answers are correct. R08-03 gives `a^(2n) Sqrt[Pi] Gamma[n + 1/2]/(2 Gamma[n + 1])`, matching the reference value 1.77829; I97-03 matches 1.00630 and costs 13 s of CPU. R08-03 is genuinely slow: it took more than 170 s of wall time even at load 16, and more than 300 s on a v0.7051 build. So it is not a recent change, and bisecting further back did not fit the time left. A profile shows the time in the definite-integral path's assumption machinery (`sume_*` / assumption rules). This is left for the calculus owner. | - |
| §6 hrep_tests intermittent abort | NOT REPRODUCED | It passes alone (28 s), and in the full unit tier at -j2 (see the test results). | - |
| §9 hard-coded symbol strings | FIXED (mostly) | 1,880 sites in 180 files were rewritten mechanically: `expr_new_symbol("X")` became `SYM_X`, and `strcmp(..->data.symbol.name, "X")` became a pointer compare. This covers all of the heaviest files and match.c's `$FlatRest$` (now `SYM_DollarFlatRestDollar`). **Left:** 244 calls whose name has no `SYM_*` entry, 20 `strcmp` calls in shapes the script does not rewrite, and about 550 `strcmp(h, "X")` calls on a `const char*` that may not be interned. | cd4707391 |
| §9 missing attributes | FIXED / INVALID | Six were FIXED: `Solve`SolveIntegers`, `Solve`CubeRootsMod`, `Solve`SolveModular`, `Solve`ThueSolveForm`, `Sum`Hypergeometric` and `Sum`Lambert`, now Protected. The stream builtins (Protected through a helper) and `Kelvin*` (Listable, NumericFunction and Protected, set in a loop) already had their attributes. | 3f808c79e |
| §9 missing docstrings | FIXED / INVALID / out of scope | Four were FIXED: `Sum`Hypergeometric`, `Sum`Lambert`, `Product`RationalInfiniteReal` and `Internal`RiemannRPrime`. `RGBColor` already had one, through `register_inert`. `IntegerSqrt` has no C registration at all; it exists only as a symbol. That is a missing-function item (§7, agent H). | 3f808c79e |
| §9 builtins not in the spec | FIXED / INVALID | Added `BooleanQ` and `SymbolName` (`expression-information.md`) and `PolynomialSqrt` (`algebra.md`). `Subsets`, `SplitBy`, `End` and `RatCanonPrototype` were already documented. | 3f808c79e |
| §9 stale SPEC.md counts | FIXED | Measured: about 900 kLoC, of which about 850 kLoC is in `.c` files, across about 1,080 modules (1,700 files with headers). | 3f808c79e |
| §9 CLAUDE.md names a monthly changelog | INVALID | CLAUDE.md already names the weekly `docs/spec/changelog/<YYYY-MM-DD>.md` files. | - |
| §9 unguarded `__int128` | FIXED | `plus.c`, `times.c`, `power.c`, `nt_util.c` and `nfunits.c` now use checked int64 (`ci_*_i64`). The solve Booker and Frye searches now use `mth_i128` behind `MTH_HAVE_INT128` (new `src/mth_int128.h`) and decline without it. `check_c99_portability.py` now flags an unguarded 128-bit type. `arithmetic.c` and `compile_vm.c` had no live use. | 88675cd6c |
| §5.3 gl_rule cache committed before built | FIXED | The rule is now built in locals and committed last. | 798aea170 |
| §5.4 O(n^4) Delaunay with no timeout poll | FIXED | It now polls `tc_deadline_passed` per outer site and declines. `TimeConstrained[MonodromyGroup[y^2 - (x^150 - 3x + 1), {x, y}], 1]` gives `$Aborted`. | 798aea170 |
| §5.21 hash-only cache keys (ar_cache, ar_qcache) | FIXED | Entries now keep a copy of their key, and a hit needs `expr_eq` as well as the hash. No regression test: a hash collision cannot be constructed from outside. | 96af8ab7c |
| §5.18 unchecked malloc/realloc | FIXED for dsolve*.c and alg_curves | Added `mth_xmalloc`, `mth_xcalloc` and `mth_xrealloc` (they report `General::nomem` and abort). `dsolve*.c` went from 395 raw calls to 0, and `alg_curves` from 143 to 0. About 10,400 raw calls remain in the rest of `src/`. | 798aea170, 8381250f4 |
| S3 rational Inverse/Det scaling | PARTLY FIXED | Both already ran on FLINT, and profiles show all the time inside FLINT. **Det:** from 25×25 it now uses `fmpz_mat_det_modular_accelerated`, which A/B-measured 2.1x to 4.2x faster on wide rational matrices. **Inverse:** the output of a generic dense rational inverse is Theta(n^3 log n) digits (about 29 million digits at n = 90). FLINT's multimodular and Dixon methods are within 10% of each other on it, so the remaining cost is writing the answer down. The Hilbert matrix itself inverts in 0.3 s at n = 90. | 076730a9e |
| S4 symbolic Det n = 10 | NOT FIXED (inherent) | The expanded answer has n! terms (10! = 3,628,800). Measured scaling n = 7 -> 8 is 10.8x for 8x as many terms, so the time is proportional to the output. Berkowitz or fraction-free elimination would produce the same n! terms. | - |
| S9 `Sum[1/i^2, {i, 1, 10^6}]` | NOT FIXED (GMP-bound) | The sum is already a balanced binary tree of `mpq_add` (`plus.c`, `plus_rational_tree`). A pure-GMP C program running the same algorithm takes 9.9 s of CPU against Mathilda's 11.4 s, under the same load. The result has a 2.9-million-bit denominator. Splitting without gcd reduction was slower (20-25 s). | - |

## Verification

- **Gates:** `make check-c99 check-messages check-tc-unwind` all OK (run after the `SYM_*`
  migration).
- **Unit tier** (`ctest -LE nightly -j2`): all 878 passed, none failed, with the Lean and
  oracle suites skipped. It ran in two parts because the first run was killed externally at
  405/878, with no failures up to that point. The other 477 suites, plus every DSolve suite
  again on the Kovacic fix, then passed 478/478. `hrep_tests` passed in both runs.
- **Nightly suites, run serially:** `solve_corpus_tests` PASS,
  `mathar_indefinite_corpus_tests` PASS, `mathar_definite_corpus_tests` PASS,
  `dsolve_corpus_2_2_35_tests` PASS, `hrep_tests` PASS. `roach_corpus_tests` still FAILs:
  R08-03 and I97-03 time out (see above).
