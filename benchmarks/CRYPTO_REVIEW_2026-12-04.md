# Group F cryptography benchmarks: review of 2026-12-04 (v0.507 → v0.6987)

This review re-runs the twenty cryptographic number-theory experiments
(`benchmarks/100-…` to `119-…`, "group F") and the standalone
`98-factorinteger-shootout`. It compares the results with the last runs, ties
each change to the commit that caused it, and ranks the next work. It extends
[`CRYPTO_GAPS.md`](CRYPTO_GAPS.md) (the roadmap of 2026-10-21) and does not
replace it. The gap IDs (C1–C8, A1–A9, P1–P11) are the ones defined there.

## 1. Inventory and when each benchmark was last run

| benchmark | what it covers | systems | last run before today | Mathilda then |
|---|---|---|---|---|
| `100-rsa-keygen` … `119-batch-gcd` (20 experiments, 149 cases) | RSA, primality, DH, discrete log, EC arithmetic, ECDSA, ElGamal, Paillier, RSA attacks, factoring cryptanalysis, Shamir, Rabin / modular square roots, lattice attacks, AES / GF(2⁸), SHA-256 / HMAC / ChaCha20, NTT ring multiplication, LWE / Kyber-lite, QR PRNGs (BBS, Goldwasser–Micali), batch GCD | Mathilda, Mathematica, Python 3.11 (gmpy2 / sympy / pycryptodome), PARI/GP 2.17.3 | **2026-10-21**: `results/2026-10-21-groupF-partial.json`, committed in `c880738ed` on 2026-10-26. It was never re-run afterwards, and `history.jsonl` has no group F row because `--only` runs are partial | **v0.507** (the header of the results file) |
| `98-factorinteger-shootout` (standalone, not in `run_all.py`) | `FactorInteger` on a seeded corpus: word-size batches, semiprimes, QS 30–90 digits, ECM, p±1, Fermat, perfect powers, Cunningham numbers | Mathilda, PARI, FLINT, Mathematica, Maxima, SymPy | 2026-10-18: `results/final-*.json` (REPORT.md is headed v0.453) | v0.453 to v0.459 |

`CRYPTO_GAPS.md` was written from the 2026-10-21 run. Its only later edits
mark C8 and P3 as fixed (discrete log, v0.524). No commit since has referred
to group F.

### How this run was made

- **Binary.** `./Mathilda` at v0.6987 (HEAD `566127520`) was copied to
  `/private/tmp/claude-501/crypto-review/`, together with a snapshot of
  `src/internal/`. Another session was rebuilding the tree.
- **Harness.** The experiment folders, `run_all.py`, `harness.*` and
  `crypto_data.*` were copied as well, so the runs could neither run `make`
  nor overwrite `REPORT.partial.md`.
- **Systems.** Mathilda, Python 3.11 and PARI/GP 2.17.3 were re-timed.
  **Mathematica was not re-run**: its column is copied from 2026-10-21, which
  is valid because Mathematica has not changed.
- **Safety limits.** Each file had a 300 s timeout, and an RSS watchdog killed
  any child process above 6 GB. Nothing was killed.
- **Noise control.** The first full run overlapped with another session's
  build, and experiments 104–107 came out about 2× slow in every system
  (PARI's 104 discrete-log row went from 24 to 41 ms). So:
  - a second full run was made, plus a Mathilda-only recheck of 104–108, 111
    and 118;
  - every number below is the **minimum over the runs**, per system and per
    case.
- **Raw data:**
  - group F: `results/2026-12-04-groupF-review-run1.json`, `-run2.json` and
    `-recheck.json`;
  - shootout: `98-factorinteger-shootout/results/review-v06987.json`.
- **Classes.** These use the CRYPTO_GAPS rule: AHEAD means Mathilda is within
  1.5× of the best of Python, PARI and the stored Mathematica time.

### A harness defect that hides six absences (fix before the next run)

`benchIf[label, "Head", expr]` decides whether a head exists with
`Names["Head"] =!= {}`. Since v0.569 (`2686e2971`, 2026-10-23, "symbols
created on read"), Mathilda interns every symbol of a statement when it parses
it, which is the reference behaviour. As a result, `ModularInverse` appears in
`Names[]` before `haveQ` runs, the case is timed against an unevaluated
expression, and it is scored **CHECK-FAIL** instead of ABSENT.

This hit six cases: `ModularInverse`, `ProvablePrimeQ`, `Convergents`,
`SqrtMod`, `Encrypt` and `KroneckerSymbol`. `run_all.py` therefore reports
"CHECK-FAIL=6" and a coverage of 84.3% that is inflated. The `REQUIRE` lines
are not affected, because those statements contain only strings.

This review counts the six as ABSENT. The fix is a one-liner in `harness.m`:
`haveQ[h_] := Names["System`" <> h] =!= {}`. It was verified: this gives `{}`
for `ModularInverse` and `{PowerMod}` for `PowerMod` after both have been
parsed.

## 2. Headline

| | 2026-10-21 (v0.507) | 2026-12-04 (v0.6987) |
|---|---|---|
| AHEAD | 52 | **61** |
| SLOWER | 67 | 75 (eight former ABSENTs and four former CHECK-FAILs now run and land here; four of October's SLOWER cases moved to AHEAD) |
| ABSENT | 21 | **13** |
| CHECK-FAIL (Mathilda computed a wrong answer) | 9 | **0** |
| WL-head coverage (REQUIRE lines) | 37 / 51 (72.5%) | 43 / 51 (84.3%; the six new heads are the bitwise family) |
| median Mathilda time ÷ its own 10-21 time (119 cases timed both runs) | — | **1.00** |
| median Mathilda ÷ PARI | 1.50× | 1.47× |
| median Mathilda ÷ Python | 1.12× | 1.04× |
| median Mathilda ÷ Mathematica (stored) | 0.81× | 0.84× |

**Since the last run, the work closed correctness and coverage gaps but did
not make the GMP kernels faster.**
- Every correctness bug from the last run is fixed (C1–C8 reproduce no more).
- The bitwise family arrived (A1), and all seven cases it blocked now run.
  The two `Hash` cases (A2) and the `Encrypt` library row are still blocked.
- Discrete log went from 630× behind PARI to 8× ahead of it.
- Three interpreter fixes made the bignum application loops
  1.3–4× faster (EC 105: median 1.8×; ECDSA 106: 2.4×):
  - `Module` locals are reclaimed (C7);
  - `Module` no longer bumps the evaluation clock;
  - binder-summary substitution.
- In-place `Association` insertion made the incremental-table BSGS **72×**
  faster.

There are two pieces of bad news:
1. **Every large ratio from October is still open:**
   - integer `ListConvolve` (P1): up to 7500×;
   - packing through `Quotient` / `Mod` (P4): 78–156×;
   - exact-rational LLL (P5): 35–147×;
   - `Sqrt` of word-size integers (P6): 10⁴×;
   - `Times @@` (P8): 13×;
   - `PrimitiveRoot` (P10): 2.9×;
   - `PolynomialRemainder` by xⁿ+1 (P11): 52×.
2. **New findings:**
   - **`InterpolatingPolynomial` over Q regressed 1.3–1.4×**.
   - **`FactorInteger` has a 40-second pathological input at 79 bits**
     (§5.1).

## 3. Mathilda changes since the 2026-10-21 run that bear on group F

Sources: `git log c880738ed^..HEAD` over `src/numbertheory/`,
`src/numbertheory/factorinteger/`, `src/bitwise/`, `src/modular.c`,
`src/facint.c`, `src/convolutions.c`, `src/times.c`, `src/power.c`,
`src/interp.c`, `src/assoc*.c`, `src/linalg/` and the evaluator, together with
`docs/spec/changelog/2026-10-19.md` … `2026-11-30.md`. There are no elliptic
curve or finite-field (`src/poly/ffield/`) changes that touch these cases.

### Changes aimed at, or directly hitting, group F

| change | commit (version) | gap | effect measured today |
|---|---|---|---|
| `BitXor` / `BitAnd` / `BitOr` / `BitNot` / `BitSet` / `BitGet` / `BitShiftLeft` / `BitShiftRight` on every surface (scalar, packed, NDArray, Compile) | `7010e4ea7` … `607f0d0f7` (v0.508–v0.517); `BitClear` `9adcee2b6` (v0.6688) | A1 | 7 ABSENT → timed. SHA-256 562 → 66 ms (8.5× faster than the no-bitwise spelling). AES ECB 159 → 83 ms. Still 8–20× behind Python (§5.3) |
| `Thread::tdlen` routed through the message funnel | `f2d14d328` (v0.514) | C6 | `Quiet[Inverse[…, Modulus -> 7]]` is clean |
| `MapThread` over a packed matrix that arrives by substitution | `3bf7acc33` (v0.518) | C3 | Kyber MapThread spelling: CHECK-FAIL → correct (1683 ms, P1-bound) |
| Discrete log: Pohlig–Hellman with BSGS / Teske-ρ (Brent), u64 Montgomery; no search cap | `36b33e087` (v0.524) | C8, P3 | 24-bit 14 527 → **3.1 ms** (PARI 25). 32-bit and 131-bit: CHECK-FAIL → 10.5 / 24.5 ms (PARI 72 / 53) |
| `NextPrime` of a bignum rational; Blake RBD weighted base order + Montgomery accumulator | `6a42d0dd9` (v0.525), `574500825` (v0.526) | — | none here (RBD is not on the Automatic path) |
| `16^^ff` base literals | `8f4b364fd` (v0.6598) | A8 | parses. The `.m` files still use `FromDigits[…, 16]` |
| Partition overhang forms `Partition[l, n, d, {kL, kR}, pad]` | `42c773fad` (v0.6396) | C4 | `Partition[{6,35,143}, 2, 2, 1, {}]` evaluates |
| `CoefficientList[p, x, n]` padded length | most likely the audit sweep `188a8f3dd` (v0.6723) | C5 | 116 `PolynomialRemainder` case: CHECK-FAIL → correct, but 2.5 s (P11) |
| `Association` updates in place: `AssociateTo`, `AppendTo` and Part assignment are O(1) amortised | `737100701` (v0.6642), merged `c695c3c48` (v0.6706) | P2 | 10 000 inserts 7.2 s → 9.6 ms. BSGS (incremental) **2907 → 40 ms** |
| In-place packed Part assignment and `AppendTo` | `0547b11e8` (v0.6643) | C2 | AES no-bitwise FIPS-197 C.1: CHECK-FAIL → correct |
| `Return` follows the reference through `Module` / `While` / `For` / pure functions | `145fa1eed` (v0.6695) | C1 | the four 102 Miller–Rabin / BPSW CHECK-FAILs are now correct, three of them AHEAD |
| `Modulus -> p` for `Det` / `Inverse` / `NullSpace` / `RowReduce` (int64 Gauss–Jordan, p < 2³¹) | `32a680dad` (v0.6734) | A3 (partial) | `Inverse[M, Modulus -> q]` ABSENT → 214 ms (PARI 18). **`LinearSolve[…, Modulus -> q]` still raises `LinearSolve::method`** |

### General evaluator work that moved the application loops

| change | commit (version) | effect on group F |
|---|---|---|
| `Module` locals reclaimed once unreferenced (548 B per call had stayed in the symbol table for the whole session) | `541d73a5b` (v0.6056), `7c607d14d` (v0.6057) | C7 fixed (`Length[Names["a$*"]]` is 0). The "tampered verify" batch that ran later no longer pays 2× (106: 2117 → 640 ms) |
| INERT symbolic fixed points; rule-bearing heads certified when no rule fires; interned-pointer symbol comparison | `b46273caa` (v0.6053), `9119a40db` (v0.6119), `c614d6b21` (v0.6120) | lower per-call cost of `Mod` / `Times` / user DownValues |
| `Plus` / `Times` borrow BigInt limbs instead of copying | `6c8b3ee68` (v0.6424) | fewer copies in 256-bit EC arithmetic |
| No evaluation-clock bump per `Module` call; binder-summary substitution skips untouched subtrees; pure functions skip parameter-free subtrees | `99ffb4287` (v0.6653), `e018d5501` (v0.6654), `3fc2dd145` (v0.6657) | EC Jacobian ladder 4001 → 992 ms (4.0×). Jacobian double-and-add 2.9×. ECDSA verify 2.4× |

No commit since 2026-10-21 touched the PowerMod / ChineseRemainder /
JacobiSymbol / PrimeQ kernels, `ListConvolve`'s exact path,
`LatticeReduce`, `PrimitiveRoot`, `ContinuedFraction`, the `Times` numeric
fold or the integer-radical extractor in `src/power.c`. The measurements agree
with that: every row bound by those kernels sits at 0.9–1.1× its October time.

## 4. Before / after, every case

Times are in ms, minimum over the runs.
- *Mathilda 10-21* is v0.507 and *Mathilda 12-04* is v0.6987.
- Python and PARI were re-measured on 2026-12-04. *MMA* is Mathematica,
  stored from 2026-10-21.
- *speed-up* is old ÷ new. *vs PARI* and *vs best* are Mathilda ÷ that time,
  so a value above 1 means Mathilda is slower.

| exp | case | Mathilda 10-21 (v0.507) | Mathilda 12-04 (v0.6987) | speed-up | Python | PARI | MMA (10-21) | vs PARI | vs best | class 10-21 → 12-04 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 100 | prim: NextPrime 1024-bit x4 | 28.8 | 29.5 | 0.98× | 29.9 | 98.0 | 117.7 | 0.30 | 0.99 | AHEAD → AHEAD |
| 100 | prim: PrimeQ 2048-bit prime x8 | 77.3 | 76.6 | 1.01× | 63.5 | 60.0 | 102.2 | 1.28 | 1.28 | AHEAD → AHEAD |
| 100 | prim: PrimeQ 2048-bit odd x400 | 101.5 | 102.0 | 0.99× | 89.3 | 189.0 | 167.4 | 0.54 | 1.14 | AHEAD → AHEAD |
| 100 | prim: PowerMod[e,-1,lambda] 2048-bit x20000 | 24.0 | 24.7 | 0.97× | 59.6 | 14.0 | 31.6 | 1.77 | 1.77 | SLOWER → SLOWER |
| 100 | app: RSA-1024 keygen x8 | 38.4 | 37.5 | 1.02× | 28.1 | 86.0 | 146.0 | 0.44 | 1.33 | AHEAD → AHEAD |
| 100 | app: RSA-2048 keygen x2 | 105.5 | 104.4 | 1.01× | 93.0 | 214.0 | 259.7 | 0.49 | 1.12 | AHEAD → AHEAD |
| 100 | prim: ModularInverse 2048-bit x20000 | — | — | — | — | — | 30.4 | — | — | ABSENT → ABSENT |
| 101 | prim: PowerMod encrypt e=65537 2048-bit x4000 | 82.8 | 82.5 | 1.00× | 73.3 | 92.0 | 113.6 | 0.90 | 1.13 | AHEAD → AHEAD |
| 101 | prim: PowerMod[list] encrypt e=65537 2048-bit x4000 | 83.7 | 81.3 | 1.03× | 71.8 | 90.0 | 113.2 | 0.90 | 1.13 | AHEAD → AHEAD |
| 101 | prim: PowerMod decrypt c^d mod n 2048-bit x50 | 111.1 | 109.1 | 1.02× | 100.0 | 145.0 | 221.2 | 0.75 | 1.09 | AHEAD → AHEAD |
| 101 | app: RSA-2048 CRT decrypt x200 | 126.6 | 125.2 | 1.01× | 1361 | 200.0 | 379.9 | 0.63 | 0.63 | AHEAD → AHEAD |
| 101 | prim: ChineseRemainder recombine 2048-bit x20000 | 190.9 | 192.2 | 0.99× | 411.9 | 144.0 | 1291 | 1.33 | 1.33 | AHEAD → AHEAD |
| 101 | app: Garner recombine 2048-bit x20000 | 92.4 | 80.6 | 1.15× | 104.4 | 21.0 | 53.2 | 3.84 | 3.84 | SLOWER → SLOWER |
| 101 | app: RSA-2048 encrypt+CRT decrypt round trip x200 | 135.1 | 132.5 | 1.02× | 1363 | 203.0 | 385.5 | 0.65 | 0.65 | AHEAD → AHEAD |
| 102 | prim: PrimeQ 512/1024/2048-bit primes x30 | 113.8 | 115.6 | 0.98× | 102.5 | 95.0 | 169.7 | 1.22 | 1.22 | AHEAD → AHEAD |
| 102 | prim: PrimeQ 1024-bit odd x2000 | 91.6 | 90.0 | 1.02× | 97.0 | 197.0 | 236.9 | 0.46 | 0.93 | AHEAD → AHEAD |
| 102 | prim: PrimeQ pseudoprimes (Carmichael/spsp/Mersenne/Fermat) x47 | 40.2 | 36.1 | 1.11× | 34.8 | 28.0 | 81.2 | 1.29 | 1.29 | AHEAD → AHEAD |
| 102 | prim: PrimeQ Mersenne 2^4423-1 | 61.4 | 51.9 | 1.18× | 50.5 | 26.0 | 76.2 | 2.00 | 2.00 | SLOWER → SLOWER |
| 102 | app: Miller-Rabin 12 bases primes x30 | — | 310.1 | — | 2544 | 361.0 | — | 0.86 | 0.86 | CHECK-FAIL → AHEAD |
| 102 | app: Miller-Rabin 12 bases pseudoprimes x47 | — | 36.9 | — | 140.1 | 27.0 | — | 1.37 | 1.37 | CHECK-FAIL → AHEAD |
| 102 | app: Baillie-PSW primes x30 | — | 478.2 | — | 897.0 | 211.0 | — | 2.27 | 2.27 | CHECK-FAIL → SLOWER |
| 102 | app: Baillie-PSW pseudoprimes x47 | 198.8 | 208.2 | 0.95× | 208.1 | 59.0 | 264.4 | 3.53 | 3.53 | SLOWER → SLOWER |
| 102 | app: Baillie-PSW 1024-bit odd x500 | — | 172.0 | — | 1395 | 229.0 | — | 0.75 | 0.75 | CHECK-FAIL → AHEAD |
| 102 | app: Miller-Rabin 12 bases (no-Return) primes x30 | 317.9 | 317.5 | 1.00× | 2525 | 372.0 | 542.8 | 0.85 | 0.85 | AHEAD → AHEAD |
| 102 | app: Miller-Rabin 12 bases (no-Return) pseudoprimes x47 | 38.1 | 36.9 | 1.03× | 140.3 | 29.0 | 64.4 | 1.27 | 1.27 | AHEAD → AHEAD |
| 102 | app: Baillie-PSW (no-Return) primes x30 | 519.2 | 481.4 | 1.08× | 896.7 | 215.0 | 457.0 | 2.24 | 2.24 | SLOWER → SLOWER |
| 102 | app: Baillie-PSW (no-Return) 1024-bit odd x500 | 182.6 | 177.5 | 1.03× | 1399 | 231.0 | 423.4 | 0.77 | 0.77 | AHEAD → AHEAD |
| 102 | prim: proven primality 256-bit prime x4 | — | — | — | — | — | 4512 | — | — | ABSENT → ABSENT |
| 103 | app: safe-prime search 256-bit x4 | 172.3 | 169.6 | 1.02× | 115.8 | 271.0 | 922.1 | 0.63 | 1.46 | SLOWER → AHEAD |
| 103 | app: safe-prime search 512-bit x2 | 721.9 | 694.0 | 1.04× | 574.4 | 1643 | 3118 | 0.42 | 1.21 | AHEAD → AHEAD |
| 103 | prim: PrimitiveRoot 256-bit safe prime x800 | 549.5 | 548.1 | 1.00× | 465.8 | 188.0 | 409.5 | 2.92 | 2.92 | SLOWER → SLOWER |
| 103 | app: primitive root of safe prime 256-bit x800 | 41.1 | 39.8 | 1.03× | 330.9 | 76.0 | 413.4 | 0.52 | 0.52 | AHEAD → AHEAD |
| 103 | prim: PowerMod 2^a mod MODP-2048 (256-bit a) x100 | 23.5 | 23.4 | 1.00× | 21.6 | 30.0 | 42.6 | 0.78 | 1.08 | AHEAD → AHEAD |
| 103 | app: MODP-2048 DH exchange x50 | 55.4 | 54.3 | 1.02× | 507.5 | 68.0 | 97.1 | 0.80 | 0.80 | AHEAD → AHEAD |
| 103 | app: subgroup validation y^q mod p MODP-2048 x100 | 245.9 | 229.0 | 1.07× | 2302 | 290.0 | 453.0 | 0.79 | 0.79 | AHEAD → AHEAD |
| 103 | prim: JacobiSymbol validation MODP-2048 x10000 | 178.8 | 174.1 | 1.03× | 151.3 | 778.0 | 2577 | 0.22 | 1.15 | AHEAD → AHEAD |
| 104 | app: BSGS 24-bit subgroup (incremental table) x4 | 2907 | 40.3 | 72× | 2.9 | 30.0 | 45.7 | 1.34 | 14 | SLOWER → SLOWER |
| 104 | app: BSGS 24-bit subgroup (bulk table) x4 | 30.6 | 35.0 | 0.87× | 3.6 | 30.0 | 17.5 | 1.17 | 9.73 | SLOWER → SLOWER |
| 104 | app: BSGS 32-bit subgroup (bulk table) x2 | 297.4 | 355.7 | 0.84× | 42.8 | 309.0 | 545.2 | 1.15 | 8.31 | SLOWER → SLOWER |
| 104 | app: Pollard rho 32-bit subgroup x2 | 1043 | 701.5 | 1.49× | 64.4 | 288.0 | 1356 | 2.44 | 11 | SLOWER → SLOWER |
| 104 | app: Pohlig-Hellman 131-bit smooth p x10 | 56.5 | 51.3 | 1.10× | 18.3 | 35.0 | 58.9 | 1.47 | 2.81 | SLOWER → SLOWER |
| 104 | prim: discrete log 24-bit subgroup x40 | 14527 | 3.1 | 4683× | 40.2 | 25.0 | 46271 | 0.12 | 0.12 | SLOWER → AHEAD |
| 104 | prim: discrete log 32-bit subgroup x10 | — | 10.5 | — | 170.6 | 72.0 | — | 0.15 | 0.15 | CHECK-FAIL → AHEAD |
| 104 | prim: discrete log 131-bit smooth p x40 | — | 24.5 | — | 89.8 | 53.0 | — | 0.46 | 0.46 | CHECK-FAIL → AHEAD |
| 105 | app: affine point add x10000 | 219.6 | 163.7 | 1.34× | 216.9 | 44.0 | 149.8 | 3.72 | 3.72 | SLOWER → SLOWER |
| 105 | app: Jacobian point add x10000 | 664.5 | 367.6 | 1.81× | 53.9 | 56.0 | 365.6 | 6.56 | 6.82 | SLOWER → SLOWER |
| 105 | app: affine point double x10000 | 219.9 | 145.5 | 1.51× | 220.9 | 46.0 | 140.4 | 3.16 | 3.16 | SLOWER → SLOWER |
| 105 | app: Jacobian point double x10000 | 399.2 | 214.2 | 1.86× | 36.9 | 41.0 | 200.0 | 5.23 | 5.81 | SLOWER → SLOWER |
| 105 | app: scalar mult affine double-and-add x64 | 649.0 | 387.9 | 1.67× | 550.9 | 114.0 | 362.8 | 3.40 | 3.40 | SLOWER → SLOWER |
| 105 | app: scalar mult Jacobian double-and-add x64 | 1915 | 671.0 | 2.85× | 105.1 | 113.0 | 649.5 | 5.94 | 6.38 | SLOWER → SLOWER |
| 105 | app: scalar mult Jacobian Montgomery ladder x64 | 4001 | 991.8 | 4.03× | 181.4 | 173.0 | 971.1 | 5.73 | 5.73 | SLOWER → SLOWER |
| 105 | prim: point add x10000 | — | — | — | — | 39.0 | — | — | — | ABSENT → ABSENT |
| 105 | prim: scalar mult k*G x64 | — | — | — | 100.5 | 32.0 | — | — | — | ABSENT → ABSENT |
| 106 | app: ECDSA sign x48 | 821.2 | 501.9 | 1.64× | 81.2 | 88.0 | 487.6 | 5.70 | 6.18 | SLOWER → SLOWER |
| 106 | app: ECDSA verify x48 (Shamir) | 1515 | 637.0 | 2.38× | 103.1 | 111.0 | 626.0 | 5.74 | 6.18 | SLOWER → SLOWER |
| 106 | app: ECDSA verify tampered x48 (Shamir) | 2117 | 640.0 | 3.31× | 104.5 | 108.0 | 628.5 | 5.93 | 6.12 | SLOWER → SLOWER |
| 106 | prim: SHA-256 of 1000 messages | — | — | — | 0.9 | — | 384.5 | — | — | ABSENT → ABSENT |
| 106 | prim: ECDSA sign x48 | — | — | — | — | 23.0 | — | — | — | ABSENT → ABSENT |
| 106 | prim: ECDSA verify x48 | — | — | — | 30.8 | 46.0 | — | — | — | ABSENT → ABSENT |
| 107 | prim: PowerMod 2048-bit x200 | 454.9 | 454.3 | 1.00× | 438.5 | 607.0 | 894.3 | 0.75 | 1.04 | AHEAD → AHEAD |
| 107 | app: ElGamal keygen x50 | 101.1 | 102.3 | 0.99× | 976.6 | 134.0 | 182.3 | 0.76 | 0.76 | AHEAD → AHEAD |
| 107 | app: ElGamal encrypt x50 | 209.7 | 211.0 | 0.99× | 2151 | 286.0 | 378.2 | 0.74 | 0.74 | AHEAD → AHEAD |
| 107 | app: ElGamal decrypt x50 (PowerMod[s,-1,p]) | 113.8 | 112.5 | 1.01× | 1128 | 155.0 | 224.7 | 0.73 | 0.73 | AHEAD → AHEAD |
| 107 | app: ElGamal decrypt x50 (s^(p-2)) | 225.2 | 228.9 | 0.98× | 2269 | 309.0 | 454.1 | 0.74 | 0.74 | AHEAD → AHEAD |
| 107 | app: homomorphic product of 50 ciphertexts + decrypt x20 | 73.5 | 72.4 | 1.01× | 696.2 | 75.0 | 102.3 | 0.97 | 0.97 | AHEAD → AHEAD |
| 107 | app: ElGamal re-randomise x50 | 207.4 | 214.8 | 0.97× | 2018 | 289.0 | 388.2 | 0.74 | 0.74 | AHEAD → AHEAD |
| 108 | app: Paillier keygen x8 (given p, q) | 57.6 | 58.7 | 0.98× | 338.6 | 40.0 | 56.1 | 1.47 | 1.47 | AHEAD → AHEAD |
| 108 | prim: PowerMod 4096-bit modulus x50 | 357.4 | 373.9 | 0.96× | 390.8 | 470.0 | 641.2 | 0.80 | 0.96 | AHEAD → AHEAD |
| 108 | app: Paillier encrypt x20 | 288.8 | 294.6 | 0.98× | 2443 | 295.0 | 380.0 | 1.00 | 1.00 | AHEAD → AHEAD |
| 108 | app: Paillier encrypt x20 (g=n+1: 1+mn) | 143.6 | 147.6 | 0.97× | 1579 | 190.0 | 228.2 | 0.78 | 0.78 | AHEAD → AHEAD |
| 108 | app: Paillier decrypt x20 | 143.0 | 144.8 | 0.99× | 1600 | 187.0 | 258.5 | 0.77 | 0.77 | AHEAD → AHEAD |
| 108 | app: homomorphic sum of 1000 ciphertexts + decrypt x10 | 133.7 | 136.8 | 0.98× | 1183 | 147.0 | 182.3 | 0.93 | 0.93 | AHEAD → AHEAD |
| 108 | app: Paillier scalar mult c^k x20 (k < n) | 142.7 | 147.2 | 0.97× | 1620 | 187.0 | 260.4 | 0.79 | 0.79 | AHEAD → AHEAD |
| 109 | prim: ContinuedFraction e/N 1024-bit x600 | 55.0 | 63.6 | 0.87× | 3196 | 29.0 | 16.3 | 2.19 | 3.89 | SLOWER → SLOWER |
| 109 | app: Wiener attack 1024-bit x20 | 64.5 | 83.8 | 0.77× | 222.1 | 21.0 | 142.3 | 3.99 | 3.99 | SLOWER → SLOWER |
| 109 | app: common-modulus attack 1024-bit x600 | 24.1 | 24.0 | 1.00× | 195.1 | 25.0 | 42.4 | 0.96 | 0.96 | AHEAD → AHEAD |
| 109 | app: Hastad broadcast e=3 x1500 | 92.8 | 98.1 | 0.95× | 695.6 | 32.0 | 153.7 | 3.07 | 3.07 | SLOWER → SLOWER |
| 109 | prim: Convergents e/N 1024-bit x40 | — | — | — | — | — | 334.7 | — | — | ABSENT → ABSENT |
| 110 | app: Pollard rho (Brent) 28-bit factor x4 | 348.7 | 388.8 | 0.90× | 49.2 | 84.0 | 552.5 | 4.63 | 7.91 | SLOWER → SLOWER |
| 110 | app: Pollard p-1 stage 1 x120 | 105.4 | 51.0 | 2.07× | 5.4 | 21.0 | 29.4 | 2.43 | 9.39 | SLOWER → SLOWER |
| 110 | app: Fermat (close primes) x4 | 3591 | 2166 | 1.66× | 0.2 | 0.0 | 128.7 | — | 10313 | SLOWER → SLOWER |
| 110 | prim: FactorInteger balanced 80-bit x25 | 58.7 | 65.6 | 0.89× | 5641 | 22.0 | 90.7 | 2.98 | 2.98 | SLOWER → SLOWER |
| 110 | prim: FactorInteger balanced 100-bit x10 | 44.3 | 45.4 | 0.98× | 4700 | 31.0 | 319.7 | 1.46 | 1.46 | AHEAD → AHEAD |
| 110 | prim: FactorInteger balanced 120-bit x3 | 38.1 | 39.3 | 0.97× | 4186 | 41.0 | 254.2 | 0.96 | 0.96 | AHEAD → AHEAD |
| 110 | prim: FactorInteger balanced 160-bit x1 | 79.0 | 85.1 | 0.93× | 52245 | 242.0 | 2700 | 0.35 | 0.35 | AHEAD → AHEAD |
| 111 | app: split 256-bit n=200 t=50 x20 | 378.3 | 361.0 | 1.05× | 38.8 | 88.0 | 229.2 | 4.10 | 9.30 | SLOWER → SLOWER |
| 111 | app: reconstruct Lagrange t=50 x20 | 164.8 | 190.9 | 0.86× | 35.5 | 47.0 | 166.1 | 4.06 | 5.38 | SLOWER → SLOWER |
| 111 | app: batch reconstruct t=50 x2000 | 104.6 | 37.7 | 2.78× | 27.9 | 33.0 | 33.4 | 1.14 | 1.35 | SLOWER → AHEAD |
| 111 | prim: InterpolatingPolynomial t=50 mod p x20 | 138.2 | 181.4 | 0.76× | 1477 | 19.0 | 57.8 | 9.55 | 9.55 | SLOWER → SLOWER |
| 111 | prim: InterpolatingPolynomial n=200 mod p x4 | 936.0 | 1268 | 0.74× | 17512 | 48.0 | 259.1 | 26 | 26 | SLOWER → SLOWER |
| 112 | app: Tonelli-Shanks 256-bit p=1mod8 x100 | 20.8 | 20.1 | 1.04× | 152.6 | 32.0 | 148.2 | 0.63 | 0.63 | AHEAD → AHEAD |
| 112 | app: Tonelli-Shanks 1024-bit p=1mod8 x10 | 16.4 | 15.7 | 1.05× | 156.2 | 24.0 | 42.2 | 0.65 | 0.65 | AHEAD → AHEAD |
| 112 | app: Cipolla 256-bit p=1mod8 x100 | 315.6 | 246.5 | 1.28× | 100.4 | 65.0 | 188.6 | 3.79 | 3.79 | SLOWER → SLOWER |
| 112 | app: Cipolla 1024-bit p=1mod8 x10 | 177.5 | 147.8 | 1.20× | 278.5 | 59.0 | 111.6 | 2.51 | 2.51 | SLOWER → SLOWER |
| 112 | prim: PowerMod[a,1/2,p] 256-bit x500 | 117.3 | 117.3 | 1.00× | 253.9 | 23.0 | 522.6 | 5.10 | 5.10 | SLOWER → SLOWER |
| 112 | prim: PowerMod[a,1/2,p] 1024-bit x40 | 130.7 | 138.2 | 0.95× | 385.4 | 37.0 | 232.1 | 3.74 | 3.74 | SLOWER → SLOWER |
| 112 | app: Rabin decrypt 512-bit n x500 | 21.8 | 21.5 | 1.01× | 128.1 | 23.0 | 120.9 | 0.93 | 0.93 | AHEAD → AHEAD |
| 112 | prim: SqrtMod 256-bit x500 | — | — | — | — | — | 0.8 | — | — | ABSENT → ABSENT |
| 113 | prim: LatticeReduce CJLOSS knapsack n=24 x20 | 2815 | 2915 | 0.97× | 1306 | 446.0 | 491.5 | 6.54 | 6.54 | SLOWER → SLOWER |
| 113 | prim: LatticeReduce CJLOSS knapsack n=32 x12 | 2416 | 2455 | 0.98× | 1045 | 69.0 | 402.0 | 36 | 36 | SLOWER → SLOWER |
| 113 | app: Merkle-Hellman decrypt n=32 x2000 | 112.7 | 104.9 | 1.07× | 14.0 | 40.0 | 95.3 | 2.62 | 7.47 | SLOWER → SLOWER |
| 113 | app: approximate-GCD secret recovery dim=9 x40 | 3191 | 3228 | 0.99× | 2401 | 22.0 | 348.1 | 147 | 147 | SLOWER → SLOWER |
| 113 | prim: LatticeReduce q-ary basis n=30 300-bit | 1837 | 1921 | 0.96× | 1252 | 24.0 | 224.1 | 80 | 80 | SLOWER → SLOWER |
| 113 | prim: LatticeReduce q-ary basis n=50 200-bit | 3524 | 3603 | 0.98× | 1875 | 79.0 | 417.5 | 46 | 46 | SLOWER → SLOWER |
| 114 | app: AES S-box generation x4 (no-bitwise) | 507.0 | 425.6 | 1.19× | 20.4 | 168.0 | 422.9 | 2.53 | 21 | SLOWER → SLOWER |
| 114 | app: AES-128 FIPS-197 C.1 x100 (no-bitwise) | — | 199.5 | — | 12.4 | 64.0 | — | 3.12 | 16 | CHECK-FAIL → SLOWER |
| 114 | app: AES-128 ECB encrypt 128 blocks (no-bitwise) | 218.7 | 159.2 | 1.37× | 12.1 | 64.0 | 169.1 | 2.49 | 13 | SLOWER → SLOWER |
| 114 | prim: GF(2^8) inverse via PolynomialExtendedGCD Modulus->2 x7650 | 174.2 | 185.4 | 0.94× | 29.4 | 34.0 | 446.3 | 5.45 | 6.32 | SLOWER → SLOWER |
| 114 | app: AES S-box generation x4 | — | 349.8 | — | 17.9 | 128.0 | 382.7 | 2.73 | 20 | ABSENT → SLOWER |
| 114 | app: AES-128 FIPS-197 C.1 x100 | — | 114.1 | — | 10.3 | 44.0 | 97.2 | 2.59 | 11 | ABSENT → SLOWER |
| 114 | app: AES-128 ECB encrypt 128 blocks | — | 82.8 | — | 9.1 | 41.0 | 97.4 | 2.02 | 9.06 | ABSENT → SLOWER |
| 114 | prim: AES-128 ECB library 65536 blocks | — | — | — | — | — | 11.0 | — | — | ABSENT → ABSENT |
| 115 | app: SHA-256 abc x40 (no-bitwise) | 561.4 | 629.5 | 0.89× | 56.9 | 132.0 | 561.6 | 4.77 | 11 | SLOWER → SLOWER |
| 115 | app: SHA-256 8x256-byte messages (no-bitwise) | 561.6 | 594.3 | 0.94× | 56.7 | 133.0 | 592.5 | 4.47 | 10 | SLOWER → SLOWER |
| 115 | app: HMAC-SHA256 RFC4231 #2 x12 (no-bitwise) | 690.0 | 702.0 | 0.98× | 68.3 | 160.0 | 679.1 | 4.39 | 10 | SLOWER → SLOWER |
| 115 | app: ChaCha20 keystream 48 blocks (no-bitwise) | 324.7 | 303.2 | 1.07× | 28.0 | 78.0 | 312.2 | 3.89 | 11 | SLOWER → SLOWER |
| 115 | app: SHA-256 abc x40 | — | 66.9 | — | 8.2 | 20.0 | 85.0 | 3.34 | 8.15 | ABSENT → SLOWER |
| 115 | app: SHA-256 8x256-byte messages | — | 66.1 | — | 8.2 | 19.0 | 81.2 | 3.48 | 8.04 | ABSENT → SLOWER |
| 115 | app: HMAC-SHA256 RFC4231 #2 x12 | — | 74.6 | — | 10.0 | 24.0 | 96.5 | 3.11 | 7.44 | ABSENT → SLOWER |
| 115 | app: ChaCha20 keystream 48 blocks | — | 85.9 | — | 7.4 | 30.0 | 102.7 | 2.86 | 12 | ABSENT → SLOWER |
| 115 | prim: Hash SHA256 8x256-byte messages x100 | — | — | — | 1.1 | — | 338.8 | — | — | ABSENT → ABSENT |
| 116 | app: NTT negacyclic mult q=12289 n=1024 x20 | 889.1 | 1009 | 0.88× | 110.8 | 661.0 | 19.2 | 1.53 | 53 | SLOWER → SLOWER |
| 116 | prim: ListConvolve negacyclic q=12289 n=1024 x4 | 1390 | 1554 | 0.89× | 1.7 | 3.0 | 0.2 | 518 | 7546 | SLOWER → SLOWER |
| 116 | app: NTT negacyclic mult q=7681 n=256 x100 | 999.9 | 1105 | 0.91× | 99.3 | 643.0 | 51.1 | 1.72 | 22 | SLOWER → SLOWER |
| 116 | prim: ListConvolve negacyclic q=7681 n=256 x100 | 2208 | 2390 | 0.92× | 3.6 | 20.0 | 2.7 | 119 | 893 | SLOWER → SLOWER |
| 116 | prim: PolynomialRemainder negacyclic q=7681 n=128 x2 | — | 2538 | — | 48.7 | 0.0 | — | — | 52 | CHECK-FAIL → SLOWER |
| 117 | prim: negacyclic polymul n=256 x200 | 4396 | 5070 | 0.87× | 6.2 | 6.0 | 4.9 | 845 | 1025 | SLOWER → SLOWER |
| 117 | prim: LWE Mod[A.s+e,q] 512x512 x200 | 772.8 | 707.8 | 1.09× | 25.8 | 1353 | 9.1 | 0.52 | 78 | SLOWER → SLOWER |
| 117 | prim: LWE batch Mod[R.A,q] 256x512x512 | 99.7 | 95.2 | 1.05× | 128.8 | 332.0 | 0.6 | 0.29 | 156 | SLOWER → SLOWER |
| 117 | app: Kyber-lite k=2 keygen+enc+dec x8 | 2272 | 1693 | 1.34× | 2.5 | 9.0 | 2.9 | 188 | 690 | SLOWER → SLOWER |
| 117 | app: Kyber-lite k=3 keygen+enc+dec x8 | 3788 | 3192 | 1.19× | 4.5 | 14.0 | 4.6 | 228 | 715 | SLOWER → SLOWER |
| 117 | app: Kyber-lite k=2 MapThread spelling x8 | — | 1683 | — | 2.5 | 9.0 | — | 187 | 677 | CHECK-FAIL → SLOWER |
| 117 | app: Regev LWE 512x512 enc+dec 256 bits | 1077 | 983.6 | 1.09× | 91.0 | 1636 | 34.1 | 0.60 | 29 | SLOWER → SLOWER |
| 117 | prim: Inverse[M,Modulus->q] 128x128 x4 | — | 214.2 | — | 16903 | 18.0 | 95.6 | 12 | 12 | ABSENT → SLOWER |
| 117 | prim: LinearSolve[M,b,Modulus->q] 128x128 x16 | — | — | — | 17026 | 27.0 | 172.6 | — | — | ABSENT → ABSENT |
| 118 | app: BBS-1024 parity x20000 bits | 43.3 | 54.4 | 0.80× | 62.6 | 20.0 | 51.1 | 2.72 | 2.72 | SLOWER → SLOWER |
| 118 | app: BBS-1024 10 bits/step x20000 steps | 43.2 | 53.3 | 0.81× | 62.8 | 21.0 | 50.0 | 2.54 | 2.54 | SLOWER → SLOWER |
| 118 | app: GM-1024 encrypt x2000 bits x10 | 52.0 | 55.9 | 0.93× | 96.2 | 21.0 | 46.5 | 2.66 | 2.66 | SLOWER → SLOWER |
| 118 | prim: JacobiSymbol GM-1024 decrypt x2000 bits x4 | 38.4 | 39.1 | 0.98× | 30.5 | 121.0 | 435.0 | 0.32 | 1.28 | AHEAD → AHEAD |
| 118 | app: GM-1024 decrypt Euler criterion x2000 bits | 107.8 | 98.3 | 1.10× | 1147 | 239.0 | 545.3 | 0.41 | 0.41 | AHEAD → AHEAD |
| 118 | prim: JacobiSymbol 1024-bit x5000x4 | 148.3 | 147.7 | 1.00× | 146.2 | 673.0 | 2226 | 0.22 | 1.01 | AHEAD → AHEAD |
| 118 | prim: KroneckerSymbol signed/even 1024-bit x5000x4 | — | — | — | — | — | 1156 | — | — | ABSENT → ABSENT |
| 119 | prim: Times@@ 1024 moduli (1M-bit product) x4 | 346.3 | 304.1 | 1.14× | 290.2 | 24.0 | 26.1 | 13 | 13 | SLOWER → SLOWER |
| 119 | prim: GCD 1024-bit pairs x1024x8 | 64.3 | 70.6 | 0.91× | 52.6 | 57.0 | 63.0 | 1.24 | 1.34 | AHEAD → AHEAD |
| 119 | app: product tree M=1024 x4 | 298.1 | 28.5 | 10× | 437.3 | 30.0 | 27.9 | 0.95 | 1.02 | SLOWER → AHEAD |
| 119 | app: remainder tree mod N^2 M=1024 | 72.6 | 72.0 | 1.01× | 2664 | 66.0 | 73.1 | 1.09 | 1.09 | AHEAD → AHEAD |
| 119 | app: batch GCD M=256 x4 | 54.6 | 55.2 | 0.99× | 743.6 | 48.0 | 54.0 | 1.15 | 1.15 | AHEAD → AHEAD |
| 119 | app: batch GCD M=1024 | 88.8 | 89.4 | 0.99× | 2701 | 80.0 | 88.3 | 1.12 | 1.12 | AHEAD → AHEAD |
| 119 | app: naive pairwise GCD M=256 (32640 GCDs) | 289.5 | 307.9 | 0.94× | 314.2 | 244.0 | 290.6 | 1.26 | 1.26 | AHEAD → AHEAD |

### 4.1 `98-factorinteger-shootout`: Mathilda and PARI re-run on the batch groups, Mathilda on the single groups (60 s cap)

| group | Mathilda v0.459 (final) | Mathilda v0.6987 | PARI (today) |
|---|---|---|---|
| u32 (2000×) | 5.6 ms | 4.4 ms | 5.0 ms |
| u63 (2000×) | 26.2 ms | 24.2 ms | 113 ms |
| semi63 (500×) | 38.3 ms | 37.8 ms | 149 ms |
| **semi96 (20×)** | 77.2 ms | 82.3 ms | **37 ms** |
| rand40 (100×) | 432 ms | 456 ms | 514 ms |
| smooth (200×) | 105 ms | 105 ms | 405 ms |
| qs50 / qs60 / qs70 | 76–109 ms / 0.61 s / 3.0–3.5 s | 70–108 ms / 0.61 s / 3.0–3.5 s | 0.28–0.31 / 3.2–3.6 / 26–31 s (v0.459 run) |
| qs80 | 27–32 s | 31–37 s (concurrent load) | 322–494 s |
| pm1 / pp1 / fermat / power / special | unchanged within noise | | |

`FactorInteger` has not changed (the only commit, RBD v0.526, is off the
Automatic path). It is still the strongest kernel in the group. Its one weak
band is **balanced 64–100-bit semiprimes**: semi96 is 2.2× behind PARI, and
110's 80-bit row is 3.0× behind (see §5.1).

## 5. Where Mathilda is still slower or ABSENT, and why

Ranked by ratio to the best system. Each entry is traced to a source file and
function.

### 5.1 New findings from this review

1. **`FactorInteger` pathological input (40 s on a 79-bit semiprime).**
   `FactorInteger[583274824302103016473349]` takes 39.5–40.6 s. The factors
   are 611925372607 × 953179669307. The same call with
   `Method -> "QuadraticSieve"` takes 7 ms, `"ECM"` 1 ms and
   `"PollardPMinus1"` 80 ms.
   - `sample(1)` puts the whole time in `fi_rels_solve` →
     `fi_gf2_dependencies` → `dense_deps`
     (`src/numbertheory/factorinteger/fi_gf2.c:483–557`).
   - So the Automatic path reaches the relation solver repeatedly, and every
     dependency gives a trivial gcd. Relations keep being added and the
     matrix keeps being re-solved.
   - Likely cause: the context in which Automatic calls `fi_split_qs` from
     `split_auto` (`fi_core.c:~495`) differs from the direct call: a
     different multiplier or RNG state, or relations carried over from an
     earlier tier. That leaves a relation set whose dependencies are
     degenerate, so `X ≡ ±Y`, or the relations are inconsistent.
   - Frequency: 0 in a sweep of 400 random 60–90-bit semiprimes, so it is
     input-specific. It is still a silent 5000× hang on an ordinary RSA-size
     toy input, and the fix belongs in Tier 0.
2. **Balanced 64–100-bit semiprimes are 2–3× behind PARI.** Profile of 25
   balanced 80-bit semiprimes:
   - typical Automatic cost: 4–6 ms each;
   - QS alone: 2.4 ms each;
   - PARI: 1.5 ms each.
   The cause is the probe ladder that runs before QS in `split_auto`: rho
   2¹³ iterations, tiny ECM, Fermat 2¹⁴, then p−1 and p+1 until the effort
   reaches 2/7 of the digit count. For a balanced semiprime every probe
   fails, so it is pure overhead.
3. **`InterpolatingPolynomial` over Q regressed 1.3–1.4×.**
   - t=50: 138 → 181 ms. n=200: 936 → 1268 ms. PARI takes 19 / 48 ms.
   - Engine A (`src/interp.c`, `ip_add` / `ip_mul` / `ip_sub`) does every
     divided-difference step as an **evaluated Expr** `Plus` / `Times` on
     Rationals, about n² evaluator calls. So it pays for every increase in
     per-call evaluator cost: the Wave 4–6 audit checks in `Plus` / `Times`,
     and the S11 Indeterminate / infinity mechanism (`4adbeb364`).
   - The same per-op drift shows in 118 BBS: 43 → 53 ms, 1.25×.
4. **`LinearSolve[…, Modulus -> q]` is still absent.** The v0.6734 Modulus
   work covered `Det` / `Inverse` / `NullSpace` / `RowReduce`. `LinearSolve`
   still rejects the option (`LinearSolve::method`).
5. **The harness CHECK-FAIL artefact** (§1).

### 5.2 Kernel gaps (one builtin, a C fix, the largest ratios)

| gap | worst cases now (Mathilda vs best) | cause, traced | where |
|---|---|---|---|
| **P1 integer `ListConvolve`** | 116 n=1024: 1555 ms vs MMA 0.2 / PARI 3 (**7500×**). 117 polymul n=256: 5070 vs 6 ms (**1000×**). Kyber-lite: 1693 / 3192 vs 2.5 / 4.5 ms (**690–715×**). NTT apps 22–53× | Exact integer inputs never reach a numeric kernel. `conv_direct_machine` / the FFT path handle only machine and MPFR leaves. Integers go through `conv_direct` → `make_term` / `combine_axis`, which build and **evaluate a `Plus` of `Times` Expr per output element**. Measured: 23 ms per n=256 call, against 6.4 ms for the same n=1024 call on reals. The result also comes back unpacked | `src/convolutions.c` (`conv_direct`, `builtin_list_convolve`); `AWARE` / `INT64_OK` in `src/pack.c`; Compile lowering |
| **P4 packing lost through `Quotient` / `Mod` of a bignum list** | 117 `Mod[A.s+e, q]` 512²: 708 ms vs MMA 9.1 (**78×**). `R.A`: 95 vs 0.6 ms (**156×**). Regev: 29× | `smallList` = `Mod[Quotient[lcgStates[…], 2^32], m]`. `lcgStates` holds a few values ≥ 2⁶³, so the list is unpacked, and `Quotient` / `Mod` give an unpacked all-int64 result that nothing repacks. Measured: the same `Mod[A.s+e, q]` on `ToPackedArray` inputs is **19× faster** (35 vs 678 ms for 200). `Map` over a packed matrix still hands unpacked rows to the function (`Map[PackedArrayQ, Partition[Range[12], 4]]` is `{False, False, False}`) | `builtin_quotient` / `builtin_mod` (`src/core.c`) and the Listable threader in the evaluator; repack-on-exit in `src/pack.c`; `Map` in `src/funcprog.c` |
| **P5 `LatticeReduce` is exact-rational LLL with δ = 3/4** | approximate-GCD dim 9: 3228 vs PARI 22 ms (**147×**). q-ary n=30: **80×**. n=50: 46×. CJLOSS n=32: **36×** | `src/linalg/latticereduce.c` runs Cohen's algorithm on GMP `mpq` Gaussian rationals (125 `mpq` sites). Every μ update is a rational op on numbers growing to O(n·log B) bits. FLINT 3.6 is already linked and ships `fmpz_lll` (L², floating-point Gram–Schmidt with exact fallback, settable δ / η) | `src/linalg/latticereduce.c` (`builtin_latticereduce`) |
| **P6 `Sqrt` of a word-size non-square** | 110 Fermat (close primes) x4: 2166 ms vs Python 0.2 (**10⁴×**, MMA 129 ms) | `power_factor_int64` (`src/power.c:~195`) trial-divides by **every integer** up to `POWER_TRIAL_LIMIT = 10⁵`, then sends the residue to `internal_factorinteger`. That is 1.7 ms per 46-bit radicand, and Fermat's loop calls it once per step | `src/power.c` (`power_factor_int64`, `power_factor_big_residue`) |
| **P11 `PolynomialRemainder[p, x^n + 1, x]`** | 116 n=128 x2: 2538 vs Python 53 / PARI <1 ms (**52×** vs Python). The probe of a 383-degree product takes 4.1 s | The generic remainder in `src/poly/poly.c` (`builtin_polynomialremainder`) runs on Expr coefficients. There is no dense univariate (FLINT `fmpz_poly` / `fmpq_poly_rem`) route and no binomial-divisor fold | `src/poly/poly.c` |
| **InterpolatingPolynomial** (P9, plus the regression above) | n=200: **26×** PARI. t=50: 9.5× | Engine A is evaluator-bound (above). The `Modulus -> p` path (`ip_solve_modular`) is a graded Vandermonde Gauss–Jordan for every degree d ≤ N, O(N⁴), where Newton is O(N²). 68 ms at n=50 | `src/interp.c` (`ip_impl` Engine A, `ip_solve_modular`) |
| **P8 `Times @@ {1024 bignums}`** | 304 vs PARI 24 ms (**12.7×**) | The numeric factors of a `Times` fold **left to right** into `num_prod` (`src/times.c:~2019`), which is O(n²) limb work. The in-language product tree is now level with PARI (28.5 ms, AHEAD), so only the builtin is slow | `src/times.c` numeric fold |
| **`Inverse[M, Modulus -> q]` 128²** | 214 vs PARI 18 ms (**12×**) | int64 Gauss–Jordan with a `%` per update, plus Expr conversion in and out, in `src/linalg/linalg_mod.c`. FLINT `nmod_mat_inv` / `nmod_mat_solve` run in about 1 ms at this size and cover p < 2⁶³ (the file caps p < 2³¹) | `src/linalg/linalg_mod.c` |
| **P10 `PrimitiveRoot`** | 256-bit safe prime x800: 548 vs PARI 188 ms (**2.9×**). A four-line Mathilda loop is 40 ms | `pr_collect_distinct_primes` (`src/numbertheory/primitiveroot.c:233`) trial-divides p−1 by **every integer** 2…10⁵ with `mpz_divisible_ui_p`, with no early exit when the cofactor becomes prime. For a safe prime, the cofactor q = (p−1)/2 is prime after the first step. `pr_decompose_odd_prime_power` also runs `mpz_probab_prime_p(·, 25)` first | `src/numbertheory/primitiveroot.c` |
| **P10 `PowerMod[a, 1/2, p]`** | 256-bit: 117 vs PARI 23 ms (**5.1×**). 1024-bit: 3.7× | `modular_root` (`src/numbertheory/powermod.c:411`) certifies the modulus on every call with `mpz_probab_prime_p(m, 25)` (BPSW + 1 MR), then runs Tonelli–Shanks. Measured on a 256-bit p ≡ 1 (mod 8): the call costs 409 µs and the certification about half of it (`PrimeQ[p]` alone is 200 µs, the same as PARI's `ispseudoprime`). PARI's `sqrt(Mod(a, p))` costs 97 µs because it does not certify p. The loop asks about the same p 500 times. The Tonelli–Shanks part (about 210 µs) is also about 2× PARI's, and there is no p ≡ 3 (mod 4) / 5 (mod 8) closed form | `src/numbertheory/powermod.c` |
| `ContinuedFraction` of a 1024-bit rational | 64 ms vs MMA 16 / PARI 29 ms (3.9×). Wiener attack 4.0× | `contfrac.c:185` runs a schoolbook Euclid (`mpz_fdiv_qr` per term) and allocates an Expr per term. FLINT `fmpq_get_cfrac` uses half-gcd | `src/contfrac.c` |
| `PrimeQ[2^4423 − 1]` | 52 vs PARI 26 ms (2.0×). BPSW pseudoprime app: 3.5× | `mth_is_prime_mpz` (`src/facint.c:41`) calls `mpz_probab_prime_p(n, 25)`, which is BPSW **plus one extra MR round**. PARI's `ispseudoprime` is BPSW only. Mersenne / Proth shapes could use Lucas–Lehmer / Proth directly | `src/facint.c` |
| `PowerMod[e, -1, λ]` 2048-bit | 24.7 vs PARI 14 ms (1.8×) | the `mpz_invert` itself is at GMP speed. The difference is per-call dispatch for a two-bignum call (about 0.5 µs) | `src/numbertheory/powermod.c` (`builtin_powermod`) |
| GF(2⁸) inverse via `PolynomialExtendedGCD[…, Modulus -> 2]` | 185 vs Python 29 ms (6.3×) | Tiny polynomials go through the general Modulus polynomial GCD machinery (conversion plus FLINT context setup per call). No small-field fast path | `src/poly/` (PolynomialExtendedGCD) |

### 5.3 Interpreter-bound application loops (P7)

There are 53 SLOWER `app:` rows. About 45 of them are not bound by P1, P4 or P5: EC 105, ECDSA 106, discrete-log 104 apps,
Pollard ρ / p−1 110, Shamir 111, Cipolla 112, AES / SHA / ChaCha 114–115,
BBS / GM 118 and Garner 101. Mathilda is 2.5–20× behind Python or PARI on
them, and it is the cost of each evaluator step that decides it:

| 100 000 iterations of `u = Mod[u q, p]` (256-bit) | Mathilda | Python 3.11 | gmpy2 | PARI |
|---|---|---|---|---|
| bare `Do` loop | 127 ms (1.27 µs/step) | 51 ms | 27 ms | 36 ms |
| through a `Module` function `f[a_, b_] := Module[{c = Mod[a b, p]}, c]` | 275 ms (2.75 µs) | 56 ms | — | 69 ms |
| empty `Do` | 2.2 ms | | | |

- **Per-step cost.** A 256-bit `Mod[Times[…]]` costs about 1.2 µs where it
  should cost 0.3 µs. Two things are paid on every step:
  - a fresh BigInt Expr is built for `u q` and then reduced;
  - two full evaluator dispatches run, for `Times` and for `Mod`.
- **Per-call cost.** A user function call adds about 1.5 µs:
  - DownValue matching;
  - `Module` localisation;
  - `Set` on the local.
- **Machine integers.** On small ints (SHA-256 with bitwise, Pollard ρ on
  28-bit) each op costs about 0.9 µs, against about 0.1 µs in CPython. The
  bitwise heads are lowered in `Compile[]`, but these loops do not
  auto-compile: they are `Module` functions over lists, not `Table` / `Sum`
  bodies.
- **Measured progress.** v0.6053–v0.6657 halved the EC and ECDSA rows. Nothing
  else on this list has moved.

### 5.4 Still ABSENT (13 cases)

| head | cases | best other | effort |
|---|---|---|---|
| `Hash[s, "SHA256" \| "SHA" \| "MD5" \| "SHA512" …, fmt]` (A2): `builtin_hash` (`src/core.c:5690`) accepts only `"Expression"` | 2 (106, 115) | hashlib 1–2 ms | S: self-contained SHA-2 / SHA-1 / MD5 in C, about 400 lines. It also unblocks HMAC and ECDSA message digests |
| `ModularInverse[a, m]` (A4) | 1 (100) | PARI 14 ms | XS: `mpz_invert` wrapper, `Listable`, ND int64 kernel |
| `KroneckerSymbol[a, n]` (A5) | 1 (118) | gmpy2 83 ms | XS: `mpz_kronecker`. Mirror `JacobiSymbol`'s ND kernel |
| `Convergents[x \| cf]` (A6) | 1 (109) | PARI 27 ms | XS: on top of `contfrac.c` |
| `SqrtMod` (not a WL head; probed only) | 1 (112) | MMA 0.8 ms | none: WL spells it `PowerMod[a, 1/2, p]` (see P10) |
| `ProvablePrimeQ` / primality certificates (A7) | 1 (102) | PARI 141 ms (APR-CL) | L: ECPP (Atkin–Morain with Hilbert class polynomials), or APR-CL |
| `LinearSolve[…, Modulus -> q]` (A3 rest) | 1 (117) | PARI 27 ms | S: FLINT `nmod_mat_solve` / `fmpz_mod_mat` |
| Elliptic-curve group heads (A9) | 4 (105 ×2, 106 ×2) | PARI `ellmul` 32–85 ms | M: WL has no such heads, so this would be an `Experimental` context. It is the only route to PARI-level EC speed, because the in-language loops are interpreter-bound |
| `Encrypt` / `GenerateSymmetricKey` (A9) | 1 (114) | MMA 11 ms | L. Low value |

## 6. Prioritised plan

Impact is the number of cases it moves, how far they move, and how central the
head is. Effort is XS (< ½ day), S (1–2 days), M (≈ 1 week) or L (weeks).
Every item follows the CLAUDE.md surface rules: ND kernel, `AWARE`, Compile
lowering, docstring, attributes, spec and changelog. Every item also gets a
group F re-run, with the §1 harness fix applied first.

### Tier 0: correctness and measurement (do first)

| # | item | impact | effort | concrete work |
|---|---|---|---|---|
| T0.1 | **FactorInteger 40 s pathology** (§5.1-1) | any Automatic call on an affected 64–100-bit composite stalls 5000× | S | Reproduce with `FactorInteger[583274824302103016473349]`. Diff the QS context Automatic builds against `Method -> "QuadraticSieve"` (multiplier, RNG, relation store), and make sure the relation set is cleared between tiers. In `fi_rels_solve`, when every one of the 64 dependencies is trivial, restart with a new multiplier or polynomial instead of growing the same matrix. Add the number and a seeded 10⁴-semiprime sweep (60–100 bits, per-case 0.5 s cap) as a ctest |
| T0.2 | Harness `haveQ` (§1) | 6 cases mis-scored; coverage overstated | XS | `haveQ[h_] := Names["System`" <> h] =!= {}` in `benchmarks/harness.m`. Re-render the reports |
| T0.3 | `LinearSolve[…, Modulus -> p]` | 1 ABSENT. Every LWE / lattice workflow uses it | S | Route through `linalg_mod.c` Gauss–Jordan (consistent / inconsistent / underdetermined forms), with `LinearSolve::nosol` |

### Tier 1: the large ratios (kernel work, high impact × low-to-medium effort)

| # | item | cases moved (ratio now) | effort | algorithm |
|---|---|---|---|---|
| **1** | **Exact integer `ListConvolve` / `ListCorrelate`** (P1) | 8 cases: 116 ListConvolve ×2 and 117 polymul plus Kyber-lite ×3 at 690–7500×, and Regev / NTT apps indirectly | M | Bound \|a\|∞·\|b\|∞·min(n,m) up front.<br>• **int64 direct** when the bound fits: a blocked O(nm) loop, with Karatsuba above about 64.<br>• **Otherwise FLINT** `fmpz_poly_mul` (Kronecker substitution / Schönhage–Strassen), or `nmod_poly_mul` when the caller reduces mod q.<br>• **Cyclic / negacyclic `{1,-1}` and `{1,1}` alignments**: fold the full product.<br>• **Packed int64 result**, an `AWARE` + `INT64_OK` entry, and a Compile lowering for rank-1 int arrays.<br>Expected: n=1024 in about 50 µs, Kyber-lite in about 5 ms (≥ 300×) |
| **2** | **Keep integer results packed through `Quotient` / `Mod` / `Map`** (P4) | 117 LWE and Regev (29–156×). Also the `/@` NTT spellings in 116 | S–M | (a) A Listable integer head whose arguments include BigInt elements and whose results are all int64 returns a packed array (repack-on-exit in the Listable threader, one O(n) type scan). (b) `Map[f, packed rank-2]` passes packed rows. (c) Check that `Dot` of packed int64 has an overflow-checked int64 / `int128` kernel. Measured upper bound: 19× on `Mod[A.s+e, q]` from packing alone |
| **3** | **`LatticeReduce` on FLINT `fmpz_lll`** (P5) | 5 cases in 113 (36–147×) | S | `fmpz_lll_context_init(&fl, δ, η, Z_BASIS, APPROX)` with δ = 0.99, η = 0.51, so the default is stronger than 3/4 and recovers the density-0.57 knapsack PARI gets. Keep the exact-mpq path for Gaussian / rational lattices and for the linearly-dependent decline. Expose δ via `Method -> {"LLL", "Delta" -> d}`. Expected: at or below PARI `qflll` (same L² algorithm). Note that `fi_rbd_lll.c` already has a private LLL to share or retire |
| **4** | **Word-size integer radicals: `Sqrt[n]`, `n^(1/k)`** (P6) | 110 Fermat (10⁴×) and every loop that calls `Sqrt` on an integer | XS–S | In `power_factor_int64`: (1) for k = 2, run `mpz_perfect_square_p` / `n_is_square` first and return at once; (2) trial-divide by **primes** (static sieve table) only up to n^{1/3}, then decide the cofactor exactly: if it has no prime factor ≤ n^{1/3}, it is prime, p·q (p ≠ q) or p², and a perfect-square test tells which. Square-part extraction needs no full factorisation. Expected: about 5 µs instead of 1.7 ms |
| **5** | **Polynomial remainder / multiply on dense univariate integer and rational polynomials** (P11, P9) | 116 PolynomialRemainder (52×), 111 InterpolatingPolynomial (9.5–26×), 114 GF(2⁸) inverse (6×) | M | Route univariate Q[x] / Z[x] / F_p[x] `PolynomialRemainder` / `PolynomialQuotient` / `PolynomialMod` to FLINT `fmpq_poly_rem` / `fmpz_mod_poly_rem` (with an xⁿ ± c fold, O(n)). Rewrite `InterpolatingPolynomial` Engine A for exact 1-D data on native `mpq` Newton divided differences, or FLINT's `fmpz_poly_interpolate_fmpz_vec` after clearing denominators, with no Expr evaluation per step. That also removes the regression. Replace `ip_solve_modular`'s O(N⁴) graded solve with Newton mod p (O(N²)), or FLINT `nmod_poly_interpolate_nmod_vec_fast` (subproduct tree, O(M(N) log N)) for 1-D data |

### Tier 2: medium ratios, small fixes

| # | item | cases (ratio) | effort | algorithm |
|---|---|---|---|---|
| 6 | **`Times` of many bignums: balanced product tree** (P8) | 119 (12.7×) | XS | In the `Times` numeric fold (`src/times.c` around the `num_prod` loop): with more than about 8 BigInt factors, multiply pairwise in a binary tree . That turns O(n²) limb work into O(M(N) log n). Expected: about 25 ms, PARI-level |
| 7 | **`PrimitiveRoot` and the `pr_collect_distinct_primes` helper** (P10) | 103 (2.9×), plus every caller: PrimitiveRootList and the Solve Diophantine ternary routes | XS | Trial-divide by primes only (sieve table), stop when p² > cofactor, and when the cofactor passes BPSW stop. For p−1 use `facint_factor_complete`, as `mo_order_mpz` already does. Test candidates g with `g^((p−1)/q) ≠ 1`, smallest g first, with early exit. Expected: under PARI |
| 8 | **`PowerMod[a, 1/k, m]` modulus certification** (P10) | 112 (3.7–5.1×) | XS | (a) A one-entry (or 16-entry) memo of the last certified-prime moduli: a loop over one p pays BPSW once. (b) Use `mth_is_prime_mpz` with pure BPSW (reps 24, see 10). (c) Closed forms: p ≡ 3 (mod 4) gives `a^((p+1)/4)`, and p ≡ 5 (mod 8) uses Atkin's formula. Only p ≡ 1 (mod 8) needs Tonelli–Shanks, and Cipolla–Lehmer is better when v₂(p−1) is large |
| 9 | **Matrix inverse / solve mod p on FLINT `nmod_mat`** | 117 Inverse (12×) and LinearSolve (A3) | S | `nmod_mat_inv` / `nmod_mat_solve` / `nmod_mat_rref` for p < 2⁶³ (Strassen-backed), `fmpz_mod_mat` above. That lifts the 2³¹ cap |
| 10 | **Primality certificate and PrimeQ trim** | 102 Mersenne (2×), BPSW apps (2–3.5×), and A7 | XS (trim) / L (ECPP) | `mpz_probab_prime_p(n, 24)`, which is plain BPSW and is what PARI runs. A Lucas–Lehmer branch when n = 2ᵖ−1, and Proth / Pépin for k·2ⁿ+1. `ProvablePrimeQ` / `PrimalityProving` by ECPP (Atkin–Morain; class-polynomial table up to discriminant about 10⁵), with a certificate as a nested list. FLINT's `fmpz_is_prime` (Pocklington / BLS plus APR-CL) is a quick proven path to about 300 digits |
| 11 | **Balanced 64–100-bit semiprimes: skip the probe ladder** | 110 80-bit (3.0×), shootout semi96 (2.2×) | S | Lower the QS crossover for 64–110-bit cofactors, after a cheap rho / tiny-ECM probe sized to find factors of up to about 25 bits. Or use a dedicated **SQUFOF / Lehman (≤ 62 bits) + u128 SIQS (63–110 bits)** route with small factor bases (msieve / yafu `tinyqs` parameters). Tune with `FI_QS_*` on the semi96 corpus. Target: ≤ PARI |
| 12 | **`ContinuedFraction` / `Convergents` on FLINT** | 109 (3.1–4.0×), plus A6 | XS | `fmpq_get_cfrac` (half-gcd) for an exact rational. Build the quotients into a packed int64 list when they fit. Add `Convergents` as a scan over the quotients |
| 13 | **Absent XS heads**: `ModularInverse`, `KroneckerSymbol`, `Hash` SHA-2 / SHA-1 / MD5 | 4 ABSENT | XS–S | As in §5.4. `ModularInverse` / `KroneckerSymbol` need int64 ND kernels in `src/ndinteger.c` and Compile lowerings, mirroring `PowerMod` / `JacobiSymbol` |

### Tier 3: the interpreter tail (P7) and protocol-level heads

| # | item | cases | effort | approach |
|---|---|---|---|---|
| 14 | **Fused modular arithmetic in the evaluator** | about 25 bignum `app:` rows (EC, ECDSA, Cipolla, BBS, Garner, Shamir) at 2.5–8× | M | Recognise `Mod[Times[a, b], m]`, `Mod[Plus[…], m]` and `Mod[a^k, m]` on integer arguments at dispatch, and compute them with one `mpz_mul` + `mpz_mod` (or `mpz_powm`). Use Montgomery / Barrett residues when m repeats, keyed on the m pointer. This avoids building the unreduced product Expr and the second dispatch. Measured headroom: 1.27 µs → about 0.4 µs per step |
| 15 | **Call overhead of small `Module` functions** | the same rows, plus 104 / 110 / 114 / 115 machine-int loops | M–L | Profile `f[a_, b_] := Module[{c = …}, c]`: 1.5 µs of call overhead against 0.07 µs in PARI. Candidates: a cached DownValue dispatch for a single all-blank rule, `Module` with no escaping locals done as an in-place stack frame, and `Set` on a local without a symbol-table write. Then let auto-compilation take `Module` bodies over machine integers and bitwise heads, so SHA-256 / ChaCha / AES loops compile. The bitwise heads already lower |
| 16 | **Native elliptic-curve arithmetic** (`Experimental`` context) | 4 ABSENT, and the route to PARI speed for 105 / 106 | M | Short-Weierstrass over F_p: Jacobian coordinates with `mpz` Montgomery multiplication (or FLINT `fmpz_mod`), wNAF scalar multiplication, Shamir's trick / joint sparse form for `aP + bQ`. Then point counting: Schoof for small p, and **SEA** (Elkies / Atkin primes with modular polynomials) for cryptographic sizes. Cornacchia gives CM / ECPP curve construction (shared with item 10) |
| 17 | **Discrete log beyond Pohlig–Hellman** | none today (104 prim is AHEAD); for completeness | L | Index calculus over F_p for prime-order subgroups of large p, where ρ needs √q (Coppersmith-style linear sieve; rational factor base, structured Gaussian elimination + Lanczos mod q). Not needed by any current case, so the lowest priority here |

### Suggested order

1. **T0.1, T0.2, T0.3.**
2. **Items 4, 6, 7, 8, 10 (trim) and 12.** Each is an XS change in one file,
   and between them they clear seven SLOWER rows.
3. **Item 1** (integer `ListConvolve`) and **item 2** (packing): the two
   largest ratios in the group.
4. **Items 3, 5 and 9**: FLINT routes for LLL, univariate polynomial
   remainder / interpolation, and modular matrices.
5. **Item 11** (semiprime band), **item 13** (absent heads), then **14–15**
   (the evaluator tail).
6. **Items 16–17** when the EC / ECPP work is wanted.

Expected class change if items 1–13 land: about 25 SLOWER → AHEAD, 4 ABSENT →
timed, and the median ratio to PARI from 1.47× to about 1.1×. The `app:` EC /
ECDSA / AES / SHA rows stay SLOWER until item 14 or 15 lands.

### Status (2026-12-05)

| item | status |
|---|---|
| T0.1 FactorInteger pathology | done, v0.6990 (QS relation hygiene) |
| T0.2 harness `haveQ` | done |
| T0.3 `LinearSolve[…, Modulus -> p]` | done, v0.6991 |
| 1 integer `ListConvolve` | done, v0.6995 |
| 2 packing through `Quotient` / `Mod` / `Map` | done, v0.6996 |
| 3 `LatticeReduce` on FLINT | done, v0.6999 |
| 4 word-size integer radicals | done, v0.6992 |
| 5 dense polynomial division, interpolation | done, v0.7001 |
| 6 `Times` product tree | done, v0.6993 |
| 7, 8, 10 (trim), 12 | done, v0.6994 |
| 9 matrices mod p on `nmod_mat` | done, v0.6998 |
| 11 64–110-bit semiprimes | done, v0.7002: 1.05–1.2× PARI at 72–96 bits, ahead from 104 |
| 13 `ModularInverse`, `KroneckerSymbol`, `Hash` digests | done, v0.7000 |
| 14 fused modular arithmetic | done, v0.7003: a 256-bit `Mod[u q, p]` step costs 0.45 µs, down from 1.06 |
| 15 call overhead | done, v0.7003 and v0.7005. v0.7003: a direct binder for `f[x_, y_]` rules and cheaper Module locals took a Module call from 2.5 to 1.5 µs. v0.7005: user definitions compiled on use, so SHA-256 takes 2.2 ms (from 63) and ChaCha20 9.3 ms (from 81). Still open: AES rounds and the table-lookup variants, and Module locals as stack frames in the interpreter |
| 16 native elliptic curves | done, v0.7004 and v0.7005 (`Experimental`EllipticCurve``). Scalar multiplication, ECDSA sign and verify are ahead of PARI. `ECOrder` counts points (CM shortcut, baby-step giant-step, Schoof), and `ECCMCurves` builds CM curves. Still open: Elkies primes (SEA), so general 256-bit counts are slow |
| 17 index calculus | not started: no case needs it |

## 7. Reproducing

```bash
# copy the binary and src/internal first if another session is building
cd benchmarks
MATHILDA_BIN=$PWD/../Mathilda HPC_PYTHON=/usr/local/bin/python3.11 \
  python3 run_all.py --only 100-119 --system mathilda,python,pari --timeout 300
# FactorInteger shootout subset
cd 98-factorinteger-shootout
MATHILDA=$PWD/../../Mathilda python3.11 run.py --engines mathilda,pari \
  --groups u32,u63,semi63,semi96,rand40,smooth --tag <tag>
```

The comparison tables were produced by a throwaway script, outside the repo,
that took the minimum over the three JSON files of 2026-12-04 per system and
per case, and read Mathematica from `2026-10-21-groupF-partial.json`.
