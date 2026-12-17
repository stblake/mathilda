# Trager integrator: adversarial review, round 6 (findings R6-A01 ... R6-D05)

This round reviewed v0.7310 (main 01d5fa8ae) on 2026-12-17. It is the last review before the return to writing *Symbolic Integration II*. Four reviewers ran in parallel on one macOS machine (load averages 3–17), so the times given are indicative.

| reviewer | area | probes |
|---|---|---|
| A | `BronsteinLazy` (v0.7309, `LazyHermite.m`), which no adversarial round had covered | ~300 calls, 39 probe files |
| B | the routes added as round-5 fixes (v0.7299–v0.7306): `reducedResidueDivisors`, `logContentFree`, rational residues over constants, `FLINT`PolynomialFieldResultant`, Root constants, component splitting, the Q(s) route | 233 probes, 158 resultant comparisons |
| C | the user-facing surface (Automatic, `Method -> "Trager"`, definite integrals, real form, messages, constraint frames, session order), and regression against a v0.7298 build | ~340 probe processes, ~600 `Integrate` calls |
| D | every item left open by rounds 3–5, re-measured; the claims about the implementation in SI II chapters 1–3 and `SI2_EXAMPLES.md` | ~60 probe files, 14 book sessions |

Each probe ran as its own `./Mathilda -file` process, with a time cap and a 2 GB memory kill. Answers were checked independently of PossibleZeroQ, as |D[A, x] − f| at 3–5 complex points to 40–50 digits. On a curve the check was made at every root y0 of F(x0, y). Integrands were built as f = D[g] along the curve, so elementarity was known by construction. Definite integrals were checked against NIntegrate to 40 digits.

Severity order: wrong answer > false certificate > crash, internal failure or hang > decline where decidable > discontinuity > bloat > perf.

---

## Verdict

**One wrong answer, R6-D01, which was outside the integrator.**
- `RootSum` held a `D[...]` in its body. `D` and `PossibleZeroQ` misread that held body, so Integrate returned 0 for 4/(x² − 2).
- Apart from R6-D01, no wrong antiderivative and no false NonElementary certificate turned up in about 1,300 calls.

**The lazy Hermite route (reviewer A) held.**
- Its verdicts agreed with the integral-basis route everywhere.
- It never certified anything, and it fell back on every nonzero remainder.
- Over a number field it fell back silently.

**The round-5 shortcuts (reviewer B) held.**
- All 24 hits of the reduced-residue-divisor shortcut verified.
- The native resultant agreed with `Resultant` on every input in scope.

**No regression from v0.7298 (reviewer C).**
- Verdicts were identical on 60 integrands × 2 methods.
- Time ratios were 0.76–1.05.

What the round did find:
- internal failures at the edges of the v0.7301–v0.7303 constant-field routes;
- two hangs that used to be quick declines;
- declines on three of the book's worked examples (E1 definite, E2 under TragerKauers, E17 spelled as radicals);
- the `Root`-of-x surface: `D` could not differentiate a `Root` of x, and Automatic declined every such integrand;
- bloat.

**Status after the fixes (v0.7311).** Every finding of the classes "wrong answer" and "internal failure" is fixed. Of the declines and hangs inside the class, all are fixed except three, and the bloat findings are fixed. The table below gives each finding's status. What remains is cost:
- R6-B04 in full;
- R6-C01's integral basis of degree 42;
- R6-D04b's definite integral, which takes about 100 s;
- the R4-C07 growth rows (reviewer D), which are unchanged.

| ID | severity | status |
|---|---|---|
| R6-D01 | wrong answer | fixed: a `RootSum` body holding an operator call is evaluated once |
| R6-A01 | internal failure / hang | fixed: approximate numbers decline at the curve entry |
| R6-B01 | internal failure | fixed: the constant field is the compositum of the curve's and the integrand's constants; a constant factor comes out only when that leaves no new constant |
| R6-B02 | internal failure | fixed: linear components of a split curve (`curveLinearIntegrate`) |
| R6-B03 | internal failure | fixed: the Gaussian split is checked exactly; the redundant re-check of the parts' sum is gone |
| R6-D04a | hang, regression | fixed: no good primes without a frame centre (an immediate decline); the function-field division over Q(params) in the power basis (253 s → 18 s for the record). Now certified in ~28 s |
| R6-D04b | hang, regression | partly: the series leaf count is no longer exponential (one limit: 250 s → 45 s). It still takes ~100 s and stays unevaluated, correctly, since the jump-corrected value fails the NIntegrate check |
| R6-B04 | hang | partly: the component over the smallest field (35 s → 1.7 s). The full integrand still runs > 600 s over Q(2^(1/6), I, Sqrt[3]) at degree 24 |
| R6-C01 | hang / memory | partly: the primitive element from the outermost atom, no lex Groebner basis (1.84 GB → 64 MB). The integral basis at degree 42 still takes > 120 s |
| R6-D02 | decline | fixed |
| Root surface (R6-C07, reviewer A) | decline | fixed: `D`/`Dt` of a Root, DerivativeDivides kernels, the Trager gate |
| R6-C02 (E17) | decline | fixed: the relative tolerance `surfaceSmallAt`; E17 98 s → 15 s |
| R6-C03 (E2) | decline | fixed: TragerKauers over Q hands a decline to Trager's construction; 73 s → 0.4 s |
| R6-C04 (E1) | silent decline | fixed: no cut at an `ArcTan[u, v]` zero with u > 0; fractional orders in `cut_side_sign` |
| R6-C05 | silent decline | fixed: Surd at the Trager gate |
| R6-A02 | decline | open: Q(params) curves that are not absolutely irreducible (`integralBasis`) |
| R6-D03 | bloat, regression | fixed: `logandWeightedRoot` (6482 → 111 leaves) |
| R6-D05 | bloat | fixed: Bertrand's norm-absorbed candidate (12,250 → 962) |
| R6-B05 | perf / bloat | fixed: the integrand's own logarithms (`curveOwnLogand`): 150 s → 0.05 s |
| R6-B06 | bloat / form | fixed: `Log[y]` for dlog(y); no Root generator; content-free radicals; idempotent pairs collapsed |
| R6-A03 | perf | open: the lazy route at high y-degree over Q is 1.3–8× slower; it stays opt-in |
| R6-A04 | option handling | open (minor) |
| R6-C06, C08, C09, C10 | bloat, real form, messages, perf | open (recorded) |

---

## Findings

### Wrong answer

#### R6-D01. A RootSum whose body holds `D[...]` integrated to 0
`Integrate[RootSum[#^2 - 2 &, (# D[Log[x - #], x]) &], x]` returned 0, although the integrand is 4/(x² − 2). Inside a sum, the RootSum term was dropped silently.

**Cause.** `RootSum` and `Function` both hold their arguments, so the `D` stayed a call. `deriv_of` then threaded D through it as `Derivative[0, 1][D][...]`. `PossibleZeroQ`'s sampler substituted x → 3 and built `D[Log[3 − #], 3]`, and it called the sum zero.

**Status: fixed (r6-fixes).** `builtin_rootsum` already evaluated a held `Evaluate` in the body for the same reason. It now does the same for a body holding `D`, `Dt`, `ReplaceAll` or `ReplaceRepeated`: the body is evaluated once, in slot form, so a global value of the bound variable cannot be captured. Test group d01.

### Internal failure / hang inside the class

_(R6-B01–B04, R6-C01 and R6-D04: see the status table above; the fixes were made in four parallel branches, F1–F4, merged into one release.)_

#### R6-A01. Approximate numbers at `TragerIntegrateCurve`
`0.5 x` on y³ = x²(x + 1) gave `internal: generalResidueResultantZero`. Some spellings hung for more than 150 s. Under `"BronsteinLazy"`, a double pole with an inexact coefficient never cancels, which cost 3299 Hermite steps.

**Status: fixed (r6-fixes).** The curve entry declines approximate numbers, as `TragerIntegrate` already did (Validate.m). All four reproducers now decline at once. Test group a01.

### Decline where decidable

#### R6-D02. Nested radicals over Q(i)
`Integrate[1/((x − 2) Sqrt[I + Sqrt[x^3 + 1]]), x, Method -> "Trager"]` gave "incomplete (nested radicals)" in 0.01 s. The elementary log-derivative test integrand did the same, while `TragerIntegrateCurve` certified the curve in 2.2 s.

**Cause.** `curveFromRadicals` (Surface.m) rejected every `_Complex` as an approximate number, including the exact `I`.

**Status: fixed (r6-fixes).** Only inexact numbers decline there now. The first integrand is certified NonElementary, and the elementary one gives `Log[x + Sqrt[I + Sqrt[1 + x^3]]]`. Both run in seconds. Test group d02.

#### `Root` objects of x (reviewers A and C: R6-C07)
`D[Root[#^3 − # − x &, 1], x]` stayed as `Derivative[1][Function][…] Derivative[1, 0][Root][…]`. The Automatic cascade declined every `Root`-of-x integrand that `Method -> "Trager"` answers.

**Status: fixed (r6-fixes).**
- **`D` of a Root.** It is now implicit differentiation, −p_x/p_t at the root. `Dt` holds the root variable constant; without that, `Dt[Root]` re-entered the rule without end.
- **DerivativeDivides.** Once `D` worked, this stage took the Root's bound polynomial as a substitution kernel and built `Root[u &, 1]`, leaking `Power::infy`. Kernels are no longer collected inside a `Function`.
- **The Trager gate.** The cascade gate admits `Root[p(#, x) &, k]` with p over Q (the Trager gate only, `g_cg_root`).
- **Result.** Six probes are answered under Automatic and verified, in about 2 s in all. Test group root.

---

## Book claims (reviewer D)

- **Transcripts:** all 14 sessions of chapters 1–3 reproduce. Only printed `Timing` values drift; E1 printed 7.61 s and now takes 9.24 s. The prose must not quote them.
- **Completeness sentences:** three in ch01 (lines 1032, 1039 and 1046) overstate the present state. The witnesses are R6-D02 (fixed), h1f (R4-A02), the R4-C07 growth rows, and the sites remaining in the completeness baseline. To be reworded once this round's fixes settle.
- **The shift search (ch03:357):** the text says "a fixed list 0, ±1, ±2, …". The code (`src/poly/qafactor.c:373`, `:1532`) tries s = 0..32, non-negative only.
- **SI2_EXAMPLES:** E1, E2, E3 and E17 exist and reproduce. E4–E16 are proposed in the book plan but not yet written.
