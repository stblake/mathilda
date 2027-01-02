# Lessons learned

## When a decision procedure is "undecided" on constants, fix the constant field, not the instance (issue #288, 2026-12-27)

- The issue asked for faster declines on two non-elementary integrals. The first
  diagnosis ("Risch can't separate x and Pi x") pointed at a special case, but
  the user asked for the structure theorems to be fixed "in a completely general
  way", and then for the Sqrt[2] analogue too. The general shape: every
  "undecided" verdict caused by constants is a statement about the constant
  field. Make each layer exact over the largest field the mathematics decides:
  algebraic constants by a primitive element and reduction mod its minimal
  polynomial, and transcendental ones as indeterminates only where a theorem
  (Lindemann-Weierstrass, Nesterenko) gives algebraic independence. Leave the
  open cases (Pi with E) undecided.
- Rule: before scoping a fix to the reported inputs, ask which layer's
  deficiency they expose, and list the sibling classes (transcendental vs.
  algebraic constants, span vs. tower RDE vs. field decision) in the plan.
- Test expectations of `$Failed`/undecided can encode the deficiency itself
  (`RationalSpan[Pi/x, {1/x}]` expected `$Failed`). When a fix turns one into a
  proof, update it with the reason, and add a test that the genuinely open case
  stays undecided.

## A parametric A/B: a new stage reachable from inside another method shows up as that method's regression (2026-11-16)

- Admitting parameters at the Trager stage also admitted them in the Trager call
  that `ParallelMixedTower` makes on each one-radical (Kummer) piece. In the
  benchmark-258 A/B, 8 of the 9 confirmed regressions came from that inner call,
  not from the stage itself. Before, ParallelMixed fell through to its own
  integrator and got a 114-leaf answer. Now Trager answered first with 257 leaves,
  because a parameter radical renders as `(-(-54 - 27 a)^-1)^(1/3)`. Simply
  putting the old integrator first would have undone 12 wins where it hangs for
  30 s. Rule: when a flag opens a procedure, list every caller of that procedure,
  not only the cascade stage. A per-call short budget ("old path first, for 3 s")
  keeps the old answer where it was fast and the new one where it hung.
- Run the `--rerun` of the flagged cases on a quiet machine before acting: 8 of
  the 17 "worse" rows in the 4-job run were load noise.
- Never put Module-local helper functions in rules whose output can stay held:
  the tidy pass left a held `With`/local `xs$` inside RootSum bodies, and
  antiderivativeQ passed while the local was still live (31 WRONG rows). Use
  top-level helpers, and let a stop rule (`r_RootSum :> r`) keep rules out of
  bodies they cannot rewrite soundly.

## Unit tests that put a private context on $ContextPath: bare names drift (2026-11-16)

- The Bronstein harness appends `Bronstein`Private`` and `Trager`Private`` to
  `$ContextPath`. Once package code had created `Bronstein`Private`a`, a bare `a` in
  a later test string resolved to it, even though `Global`a` existed and `Global``
  comes first on the path. `context_resolve_name` probed `"Global`a"`, but Global
  symbols are stored under the bare key, so the probe always missed. FIXED: the
  resolver now tests the bare key (SymbolDef with home `Global``) at `Global``'s
  position in the search order.
- Ground truth (checked on the reference kernel): $ContextPath is searched IN
  ORDER and $Context only after it. After `tt = 1` and a package exporting `tt`,
  bare `tt` is the PACKAGE symbol (EndPackage puts it ahead of Global`), with a
  `tt::shdw` warning. A first fix that probed Global` first when it was
  `$Context` broke 56 DifferentialForms cases (the driver's top-level
  `With[{t = ...}]` had created Global`t before the package exported `t`). Rule:
  check a context-resolution "rule" against the kernel before coding it, and run
  the package harnesses, not just the context unit tests.
- What still holds after the fix (this is the reference rule, not a defect): a
  bare name resolves to the path context's symbol when NO `Global`` symbol of
  that name exists yet. Harness strings go through `parse_expression`, which does
  not materialise symbols, so a parameter never assigned or read through the REPL
  reader may still not exist in `Global``.
- Symptom of the drift: data built in one statement (with `Global`a`) and a
  parameter list from a later one (with `Bronstein`Private`a`) disagree. A
  specialisation then substituted nothing, a parameter reached mod-p reduction as
  a variable, and the prime search hung. Package pattern variables `a_` also
  capture `Bronstein`Private`a` used as a parameter.
- Rule: in harness strings, a parameter that is also a package local's name is
  safest spelled with its context (`Global`a`), or bound once (`pa = a`) and
  reused. Any stage that reduces mod p must check that its input carries no stray
  symbol, so the failure is an Internal error, not a hang.

## A local performance fix is a pattern: apply it system-wide (2026-11-02)

- **Correction.** I replaced the `strcmp` fallback in the match environment
  with interned-pointer compares, then went back to FeynCalc profiling. The
  user: "The replacement of a strcmp with a SYM_ name should be done system
  wide, where appropriate."
- **Rule.** When a fix removes a cost through a mechanism the codebase already
  has (the interned `SYM_*` pointers, the cached `symbol.def`), grep for every
  other instance of the same shape in the same session. Change those that are
  provably equivalent, and list the ones left alone with a reason. The sweep
  found 1137 more sites in 113 files.
- **How.** For a mechanical sweep this broad, use one subagent in a worktree.
  Exclude the files being edited concurrently. Give it an explicit provenance
  rule: convert only where the string provably holds an interned name. It
  reports what it skipped and why. Review the skip list for semantic decisions
  (here: interning a Global-named literal early would make it System).
- **Pointer-only key contracts need their tests swept too.** Making
  `env_get` / `env_set` pointer-only broke two unit suites that passed string
  literals. The ctest binaries had been built before the change, so the full
  run missed it. Rebuild the suites after any contract change, before
  committing.

## Together / Cancel / Apart, second half: where the time really went (2026-10-28)

- **A new engine can be slower than the code it replaced on one shape.** On a
  continued fraction the factored engine was 3x slower than `MATHILDA_RATFUN=off`,
  because it made every inner sum's denominator squarefree (a gcd per level) and
  then inverted that denominator into a numerator. Keep the kill switch and A/B
  against it on each family. A "the old path was faster" row is a bug report.
- **Ask which level's work reaches the answer.** Normalisation required by the
  output form (squarefree, content) belongs at the outermost level only. A
  `nest` counter in the context separates the top sum from the inner ones at no
  cost.
- **Measure the stages before optimising one.** Two plausible fixes (no
  renormalisation of moved factors, one multiply per one-denominator sum)
  changed nothing. Stage timers showed the output evaluation was a third of
  every call, and the profile then showed FLINT's small allocations (via the
  `tc_flint_*` wrappers) dominating the rest. `sample` cannot attribute a
  deeply recursive call (the stack is truncated), so profile a shallow
  instance (depth 8) that does the same work per level.
- **Skipping the evaluator is safe only with a cross-check.** The canonical
  direct build is sorted with the comparator Plus/Times use and certified with
  `eval_mark_fixed_point`. Before relying on it, `MATHILDA_RATFUN_DIRECT_CHECK=1`
  compared it with the evaluated build on every corpus (2130 direct answers, 0
  differences), and a counter confirmed the direct path really ran. The build
  declines where evaluation does more than sort (E^u generators, power atoms,
  rules on Plus/Times/Power).
- **sympy timings in a warm harness are cache hits.** `cancel` of 50 summands is
  39 ms after a warm-up and 8.7 s cold. Clear the cache before each timed run.
- **Re-run the whole shootout before closing, against the previous release.**
  The per-family table against v0.6072 found three regressions that no
  targeted timing had shown, all from a form change (v0.6073's factored output)
  on paths the later perf work never touched.
- **A slow form can also be a wrong form.** The Modulus regression came from
  fully factoring the denominator mod p, and probing the reference showed it
  never factors: it writes the same gcd-free basis as over Q. The fix that
  matched the reference also removed the cost. Probe the reference before
  optimising the work behind a form.
- **On a loaded machine, compare binaries interleaved.** With load ~3, runs
  minutes apart moved 10-40%. Alternating the v0.6072 and new binaries on the
  same inputs (best of three each) gave stable ratios. Running the new binary
  in both forms (`MATHILDA_TOGETHER_FORM=expanded`) separated the engine's
  cost from the form's.
- **A corpus generator can silently produce nothing.** `Sum[f, {n}]` (no
  iterator variable) never evaluates, so a third of a random Modulus corpus
  was unevaluated input in both binaries, and the byte A/B "passed". Check
  that the inputs evaluated before trusting an A/B over them.
- **A baseline you add can move every ratio.** Maxima in the weekly job made
  some cases "slower" with no Mathilda change. The trend section now says so
  when a baseline is new since the last run.

## Together / Cancel / Apart engine: invariants, oracles, process hygiene (2026-10-28)

- **An invariant enforced at one entry point is only as good as the paths that
  bypass it.** `rf_push` normalises and merges every factor, and the code assumed
  every monomial factor was a single generator. Two bugs were paths that skipped it:
  the monomial split swapped the quotient into place, so `x^3 (2x-3)` sat next to
  an unmerged `(3-2x)` and the single-term pass looped; and a split numerator left
  `x^3` whole, which the mono-mono coprimality shortcut then treated as coprime to
  `x`. Route every construction through the normalising push.
- **The "old output" is not one engine.** Byte-comparing the new engine against
  v0.6071 found differences that were the OLD system disagreeing with itself:
  ratcanon expanded and sign-flipped Cancel terms, while the classical path
  returned them untouched. Leaving an uncancelled term alone is the principled rule. Pick the
  principled rule, then check it against the full suite. Don't chase the byte
  form of whichever legacy path happened to fire.
- **A wrapper that passes results through must accept the representation it
  hands out.** Rendering bare-Gaussian results as `Complex` also changed the
  output of `rat_gaussian_field`, which maps `I -> AlgebraicNumber` and requires
  `AlgebraicNumber` back. It declined silently, and Cancel fell to an UNREDUCED
  classical answer. Thread a flag ("the input was bare") instead of changing a
  shared renderer.
- **A pinned abstention can turn into an improvement.** `gruntz_stress` expected
  `Limit[E^(E^(E^(x + E^-x)))/E^(E^(E^x)), ...]` to stay unevaluated, and the new
  engine computes it. Derive the value (here infinity, from
  e^x (e^(e^-x) - 1) -> 1) before moving the case into the evaluated tests.
- **`pkill -f` takes a regex.** `pkill -f "st.m"` matched every process with
  "st" + one character + "m" in its command line. Kill by PID (`$!`, `pgrep -f`
  with an anchored, escaped pattern), never by a short loose pattern.
- **`script -q /dev/null cmd` returns 0 whatever cmd returns** on macOS. A suite
  A/B that keys on rc saw "0 nonzero" on both sides. Diff the `^FAIL` lines and the
  completion line instead.
- **A seeded stress test must check that it generated what it meant to.**
  `Sum[..., {RandomInteger[...]}]` stays unevaluated (Sum holds its iterator), so
  the "random rational functions" were inert `Sum` objects and every check
  compared garbage. Print a few generated inputs before trusting the loop.

## Factor review: field round trips and subagent claims (2026-10-27)

- **Map a field element back with the generator the engine used, never an assumed
  one.** The Gaussian Cancel fix wrote `I` as `AlgebraicNumber[I, {0, 1}]` and mapped
  results back with `AlgebraicNumber[_, {a, b}] :> a + b I`. The field engine can
  return its elements over another root of x^2 + 1, so imaginary parts silently
  flipped sign and a ParallelMixedTower antiderivative stopped differentiating back.
  The rule is `AlgebraicNumber[t_, {a_, b_}] :> a + b t`. Any round trip through a
  representation change needs a numeric equivalence stress test (random inputs,
  `Abs[N[(r - e) /. pts, 30]]`), not only exact-output unit tests.
- **A "reduced" counter in a stress test catches a fix that never fires.** The
  first Gaussian stress run reported 0 wrong answers, but it also reported 0
  reductions: multivariate inputs declined in the narrow entry point I had called.
  Count the effect as well as the errors.
- **Verify a subagent's "fails on the base commit" claim against a base build.**
  The extension worker reported `intrat_tests` as pre-existing; a worktree at the
  base commit passed it, and the failure was mine (a FactorSquareFree sign change
  surfacing in an ArcTan argument). Bisect regressions with one base worktree,
  checking out each commit and rebuilding incrementally.
- **A changed solution count is not automatically a regression.** Solve's
  `Tan[x + y] - Tan[x - 2 y] == 1` went from 8 families to 6. Two of the old ones
  came from the root 0 of a quartic with no constant term (`-I Log[Sqrt[0]]`), which
  the new kernel-aware Factor split off. Read the solutions before restoring a count.

## Parser change => parser tests only; and soft-assert FAILs are silent (2026-10-19, issue #100)

- Correction: I launched the full 555-binary suite (and a HEAD worktree for A/B
  triage) for a lexer + matcher fix. The user: "We should only need to run the
  parser tests for a parser change!" Run `parse_tests`, `parser_precision_tests`, the
  directly touched suites (match/patterns/replace/print when those files changed) and
  the new tests -- nothing more unless asked.
- Settle WL semantics with the local `wolframscript` before writing code or test
  expectations. It overturned two confident assumptions here (`_..` is a WL syntax
  error, `_...` is `(_.)..`; `x:p..` before `y___` is shortest-first).
- The unit tests' `assert` is soft (NDEBUG): a suite prints `FAIL:` and still exits 0
  and prints "All ... passed". Grep logs for `FAIL`, never trust rc or the summary.
  Eight such stale/wrong expectations had accumulated unnoticed (v0.464 Series
  layout, v0.465 InputForm digits, BitLength[-4], a Compile "overflow" that fit).

## ParallelMixedTower nested-radical antiderivatives were branch-split (correct only on x>0) (2026-09-25)

`Integrate[Sqrt[x + Sqrt[x]], x, Method -> "ParallelMixedTower"]` returned
`1/4 Log[x^(1/4)+Sqrt[1+Sqrt[x]]] + 1/12 Sqrt[1+Sqrt[x]](-3 x^(1/4)+2 x^(3/4)+8 x^(5/4))`.
It looks wrong (derivative simplifies to `x^(1/4) Sqrt[1+Sqrt[x]]`, not the integrand) but is
a *correct* antiderivative for x>0 — the two forms are equal there since
`Sqrt[x+Sqrt[x]] = Sqrt[Sqrt[x](1+Sqrt[x])] = x^(1/4) Sqrt[1+Sqrt[x]]`. The real defect the
user flagged: it is correct **only** on x>0. Lessons:

- **Real-only diff-back is NOT proof of global correctness.** ParallelMixedTower's
  verify-or-decline gate (`src/internal/mixed/ParallelMixed.m` ~2130) samples only
  positive-real rationals, where a branch-split form `Sqrt[a]Sqrt[b]` matches `Sqrt[a b]`.
  It cannot catch (and never will catch) a form that is wrong off the positive reals. When
  judging a radical antiderivative, diff-back at NEGATIVE and COMPLEX points.
- **Root cause was branch-unsafe radical splitting at construction, not the gate.**
  `BuildTower`'s `rootNormalize` pulled a generator factor out from under a root
  (`Sqrt[Sqrt[x]] = x^(1/4)`), an application of `Sqrt[a b]=Sqrt[a]Sqrt[b]` (valid only for
  a,b>0). Fix (v0.192): only do that split when it lowers genus (fused squarefree radicand
  degree ≥ 3, or a radical already exists); a genus-0 conic (deg ≤ 2, `q === None`) stays
  fused as the simple radical `y^2=q`, so back-sub `y -> Sqrt[q]` is globally faithful. The
  genus-reducing split (cubic `Sqrt[2 t(1+t^2)]`) is preserved. Charlwood 48/50 unchanged;
  only P9/A35 re-form (both improvements). See memory
  `project_parallelmixedtower_branch_fidelity_genus0_fuse`.

## A cascade method that recurses `DSolve` can leak/hang through the shared engine, and can hijack callers (2026-09-02)

Landing DSolve M9 (the 8 SymPy parity methods) surfaced three traps worth keeping:

- **`Factor`/`FactorList` on raw funcapps is a hang AND a wrong answer.**
  `FactorList[y'[x] - 2 Sqrt[y[x]]]` never returns; `FactorList[(y'[x])^2 - 4 y[x]]`
  returns `(y'-2)(y'+2)` (drops the `y[x]`). Putting `Factorable` at the FRONT of the
  cascade meant it ran `FactorList` on every equation (incl. recursive sub-equations),
  wedging `DSolve[y'==2Sqrt[y]]` — which was fine on clean `main`, so *my code caused it*.
  Always substitute funcapps → plain symbols and gate `PolynomialQ` before Factor. See
  [[project_dsolve_factorlist_funcapp_hangs]].

- **A front-of-cascade method that recurses can hijack recursive callers.** Factoring
  `p·p' == p²/y` (stage-1 of `AutonomousReduction`) as `p·(p'−p/y)` and returning the
  trivial `p==0` branch FIRST broke `AutonomousReduction` (it takes the first
  sub-solution). Fix: only recurse on genuine DIFFERENTIAL factors (containing a
  derivative), never the bare-function factor. The lesson: adding an EARLY cascade method
  perturbs every *internal* `DSolve` recursion, not just the user's top call — re-run the
  full suite, and expect existing "declines" tests to change (they did:
  `FirstOrderPowerSeries` in auto turned `y'==Sqrt[x+y]` from unevaluated into a series →
  made it pinned-only).

- **Diff an existing sibling before blaming your new method for a valgrind leak.**
  `AlmostLinear` grew per-call; so did the long-shipped `LinearFirstOrder` and a bare
  `Integrate[Exp[x] Sin[x], x]` — a pre-existing `Integrate`-engine leak
  (`integrate.c` ~920/256), not mine. `constcoeff` (variation-of-parameters) is exactly
  flat, which is what proved the engine baseline. See
  [[project_dsolve_integrate_engine_percall_leak]].

Also: use `Expand`, not `Simplify`, before `Coefficient[·, Cos[b x]]` — Simplify rewrites
`Cos[2x]` and the extraction silently returns 0.

## `PossibleZeroQ` is a self-contained numeric/structural test — never call `Simplify` (2026-08-07)

Adding `Assumptions` support to `PossibleZeroQ`, my first design used an
assumption-aware `Simplify[expr, Assumptions -> a] === 0` rescue as a symbolic
fast path. The user corrected this: **`PossibleZeroQ` must not use `Simplify` —
it is a core design principle that it stays a self-contained numeric/structural
zero-test.** The elegant, more general fix was to make the existing
Schwartz–Zippel sampler *assumption-aware* — draw only values that conform to
the assumed region (integer/real/complex domain, sign, finite range, Re/Im-part
constraints) — so an identity that holds only there is recognised with no
symbolic layer at all. It also covers strictly more cases than `Simplify` did
(branch cuts, `Conjugate`/`Re`/`Im`, `BesselJ`/`Zeta`/`Gamma`).

Two rules this crystallised:
- **Under assumptions, trust only a `True` verdict from the unconditional exact
  stages; never their `False`.** `trigexp_rational_is_zero(Exp[2 Pi I k] - 1)`
  rigorously returns `False` (nonzero as a function of *continuous* `k`) yet the
  expression is identically zero for integer `k`. Constrained sampling must be
  the sole arbiter of `False` once assumptions are in play.
- **Correctness is soundness-only: never sample outside the assumed region.**
  Over-restricting a sample spec is always safe (an identity on a region holds
  on any subset); the one bug is drawing a non-conforming point, which
  misreports a genuine identity as non-zero. See [[project_possiblezeroq_decay_false_positive]].

## A coarse global cache key needs a finer *rule* epoch, not a rewrite (2026-08-05)

The evaluator memoizes fixed points against one global clock; every symbol-table
mutation bumps it, so an iterator's OwnValue rebind invalidated *all* cached
values and re-canonicalised loop-invariant data O(n) per step. The instinct is
"add dependency tracking" — a large, risky evaluator change. The elegant fix was
much smaller: a **second, finer epoch** (`g_last_rule_change_clock`) that advances
only on mutations which change how a *head* evaluates, plus a per-node "this value
depends on nothing mutable" flag (GROUND) stolen from a spare bit of an existing
field. A node that is GROUND and stamped after the last rule change is still a
fixed point regardless of the coarse clock.

Two rules this crystallised:
- **Correctness came from a whitelist, not a predicate.** "Any Protected head with
  no rules" *looks* safe but is unsound — `Plus`/`RandomReal` are Protected yet
  their builtins can read mutable global state, so a naive predicate could freeze
  a value that isn't actually constant. Restricting GROUND to six inert structural
  constructors (`List`/`Association`/`Rule`/`RuleDelayed`/`Complex`/`Rational`)
  whose canonical form is a pure function of args is what makes the freeze provably
  correct. When a "clever" predicate almost works, ask what mutable state each
  admitted case can secretly read.
- **Steal a bit before growing the struct.** The flag rode in the top bit of a
  64-bit monotone clock (unreachable 2^63), so `sizeof(Expr)` stayed 48 B on a
  system with millions of nodes. A new `uint8_t` field would have cost 8 B/node to
  alignment. The zero-cost encoding was worth updating the three comparison sites
  to mask.

## "Aware and slow" is a category the audit cannot see (2026-08-01)

`tools/check_packed_aware.py` answers one question: *does every head with an
NDArray fast path opt in?* It reported clean while `Extract`, `MatrixPower`,
`PseudoInverse` and `LeastSquares` were all on the `AWARE` list AND all
throwing the buffer away on their own first line — two of them by 3-4 orders of
magnitude. The opt-in is necessary and not sufficient.

The static check cannot close this: it looks for the *presence* of a dispatch,
and every one of those four had a dispatch (`linalg_delist_and_reeval` is a
dispatch). What sees it is `MATHILDA_PACK_DIAG=gate`, because its report covers
the **post**-gate — the materialisation that happens when a node comes to rest
with a buffer still in it. Run that before believing the audit.

Rule: when a head is on `AWARE` and still measures slow, do not re-read the
allowlist. Run `MATHILDA_PACK_DIAG=gate` and look at whether it appears; if it
does, the builtin is declining, not the gate.

## A fast kernel with a slow twin is where wrong answers hide (2026-08-01)

`sf_machine_productlog` returned **-338.392** for `ProductLog[1.01]` (answer:
0.5707) and nothing caught it, because the interpreter's scalar `ProductLog`
goes to MPFR and was always right. The two paths were never compared, so the
value tests all exercised the correct one. The *only* symptom was a speed row on
a coverage sweep: the array kernel failed on ~1 element in 10^5 and abandoned
the buffer to MPFR, which showed up as 28 us/element.

Two rules out of it:

1. **Whenever a head has both an MPFR path and a machine kernel, the test must
   name the machine one** — `Compile[{x}, f[x]]` or a packed array. An
   `assert_eval_eq("f[1.01]", ...)` tests neither.
2. **A kernel should verify its own answer when the algorithm is iterative.**
   Checking the defining equation costs one `log` against four Halley steps, and
   returning `false` is not an error — it is the kernel contract's "no usable
   value", which degrades to the correct path. "The iteration converges" is a
   claim about the starting guess, and starting guesses have domains.

## Making a head PACK breaks every internal consumer that walks its result (2026-08-01)

Adding `pack_offer` to `RowReduce`'s result was a one-line bonus on top of an
exactness fix. It silently broke `NullSpace`, `MatrixRank`, `PseudoInverse`,
`Inverse`, `Apart` and the eigen solver — six internal call sites that take
`RowReduce`'s output and walk it with `get_tensor_dims` / `flatten_tensor` /
`data.function.arg_count`. `get_tensor_dims` returns 0 for an `EXPR_NDARRAY`, so
`NullSpace` of a machine matrix came back **UNEVALUATED at 16x16 and worked at
14x14** — the break appears only above the 250-element packing threshold.

`pack.h` documents this precisely ("THE ONE GAP THE GATE DOES NOT COVER ... use
`pack_eval_plain` at any internal evaluate() whose result is then walked
structurally") and even lists the heads to watch. `RowReduce` was not on that
list because it had never packed before — which is the point: **the list is of
heads that pack TODAY, so adding a new one makes the list stale in the same
commit.**

Rules:

1. Before adding `pack_offer` to a head, `grep -rn "SYM_<Head>" src/` and fix
   every internal caller with `pack_eval_plain` in the same change.
2. Then add the head to pack.h's list, so the next person greps a current one.
3. **Test on both sides of the 250-element threshold.** A test at one size only
   proves whichever side it happened to land on, and the natural small test case
   lands on the safe side.

Found by asking "what else consumes this?" after the change was already green —
the full suite did not catch it, because no existing test crossed the threshold
for these heads.

## Reasoning by analogy from a fix that just worked is still guessing (2026-08-01)

Having found that `DiagonalMatrix`'s exact zeros were wrong against Mathematica,
I filed `RowReduce` as the same bug — "of a machine-real matrix it should be
uniformly machine-real, exactly as `DiagonalMatrix` should be". It reads like a
deduction. It was an analogy, and it was false: Mathematica's
`RowReduce[{{2., 4.}, {1., 3.}}]` is `{{1, 0.}, {0, 1}}`, heads
`{Integer, Real, Integer, Integer}`, `PackedArrayQ` False. Mathematica's own
RREF of a machine matrix is two-headed.

So within one day the SAME unverified-claim mistake happened twice, the second
time immediately after writing a lesson about the first. The pattern is not
"assume Mathematica agrees" — it is **stating a fact about another system in
prose instead of running it**, which costs ten seconds.

The durable fix is not a resolution, it is a mechanism:
`tools/check_array_exactness.py` will not accept an EXEMPT entry without the
Mathematica output pasted into it. If the claim cannot be quoted, it cannot be
relied on.

(The `RowReduce` change shipped anyway — but as a *stated divergence* from
Mathematica on the project's own rule, which is a different and honest thing
from an unnoticed one.)

## A constraint that excuses a slow path must be tested (2026-08-01)

`DiagonalMatrix` of a `Real` diagonal was 320x behind NumPy, and I wrote down
why: the off-diagonal zeros are exact `Integer`s, so the matrix has two heads
and no uniform buffer holds it — *"that is Mathematica's answer too"*. I put
that in a code comment, in the changelog, in `performance.md`, and filed the row
in the HPC plan against item 10.1 as a known design gap.

It took one `wolframscript` call to disprove. Mathematica gives
`{{1., 0., 0.}, {0., 2., 0.}, {0., 0., 3.}}` — all `Real`, packed array. The
*constraint was the bug*, and it was the only thing keeping the slow path alive.
Correcting the exactness made the matrix one dtype: 70.2 ms → 263 µs.

Rule: when a measurement is bad and the explanation is "we can't, because
correctness requires X", **verify X before writing it down**. A constraint that
conveniently excuses a slow path is exactly the one to check, and the check is
usually cheaper than the sentence justifying it. `wolframscript` is at
`/Applications/Mathematica.app/Contents/MacOS/wolframscript` on this machine.

Corollary: the same session had the same defect in `Subdivide`
(`Subdivide[0, 1., 4]` kept an exact `0`) and I did not notice it until the
Mathematica probe, because I had reasoned from the same wrong premise in both
places.

## An EXEMPT entry needs its reason, and then it pays (2026-08-01)

`ConjugateTranspose` sat in the packed-aware audit's `EXEMPT` table with:
"its NDArray path does not handle rank 1 and comes back UNEVALUATED as
Conjugate[Transpose[v]]". That note turned a 195x-vs-NumPy row into a ten-minute
fix, because it named the precondition instead of just recording a decision.
Keep writing them; the difference between "considered and rejected" and "never
noticed" is worth more than the exemption itself.

## Do not reproduce an Orderless fold's rounding (2026-08-01)

`Subdivide` built `Times[i, span, Power[n, -1]]` per point and let the evaluator
fold it. `Times` is `Orderless`, so its factors are sorted **by value** and
folded left to right — meaning the exact-to-Real transition happens at whichever
factor the `Real` operand happens to sort after, and the last bit of the answer
depends on the magnitudes of the inputs. There is nothing there to preserve.

When replacing such a path, do not try to match it bit-for-bit (I tried; 349719
of 10^6 points agreed). Pick the rule the reference systems use, check
bit-for-bit against **them**, and write down in the code that the change was
deliberate. `numpy.linspace` and Mathematica both compute `min + i*step`, and
Mathilda now agrees with `linspace` on every element.

## No NIntegrate crosscheck inside Integrate — verify correct-by-construction (2026-07-08)

The definite-integral methods in `Integrate` must NEVER validate a symbolic
result against `NIntegrate` (or any numeric quadrature). The project philosophy
(see the residue method `integrate_residue.c` and the cascade-ordering lesson) is
**correct-by-construction**: deterministic methods gated by symbolic
convergence/assumption conditions, with symbolic self-verification only
(`PossibleZeroQ`, `Simplify`, exact base values).

For the DiffUnderInt (Feynman) method specifically, this is both a rule and a
gift: the Conrad §12 conditional-convergence trap (differentiating `∫sin(tx)/x`
into the divergent `∫cos(tx)`) is caught automatically because the inner
`Integrate[∂_p f, {x,a,b}]` fails to close / returns divergent under the engine's
own gates — so we skip that parameter. Verification = symbolic derivative check
`PossibleZeroQ[D[I,p] − J]` + an EXACT base value `I(p0)` (zero-integrand or the
engine's exact `Integrate` of `f|_{p→p0}`), never a numeric compare.

Test-side numeric comparison (`N[result - expected]` in `test_*.c`) is fine — the
prohibition is on numerics *inside* the `Integrate` code path.

## Carving a C file into regions: grep ALL return types, not just the obvious one (2026-06-07)

When splitting `arithmetic.c` into `numbertheory.c`, I mapped function
boundaries with `grep '^(static )?Expr\*|^void .*_init|^static Expr'`. That
pattern misses functions returning `int`/`bool`/other types. Two such groups
sat *inside* the span I was moving and silently broke the cut:
- PowerMod's `static int` modular-root helpers (modroot_brute, tonelli_shanks,
  hensel_lift, modular_root) — needed to move WITH PowerMod.
- The `bool`/`int` numeric predicates (is_infinity_sym, expr_numeric_sign,
  is_neg_infinity_form) — core helpers used by plus/times/power that had to
  STAY, even though they were physically interleaved among NT builtins.

Rule: before choosing line ranges, enumerate every top-level definition with a
return-type-agnostic grep like
`grep -nE '^[A-Za-z_].*\b[a-z_]+\s*\(' file.c` (or list all of `Expr*`, `int`,
`bool`, `void`, `static ...`). Then classify each by concern, not by file
position — interleaved code means contiguous line ranges rarely equal one
concern. The main build can link fine while the test build (fixed COMMON_SRC)
exposes the misplacement, so always build BOTH after a move.

## Power / Times radical canonicalisation are coupled (2026-05-24)

### `Power[N, p/q]` splitting and Times "generalised radical fusion" are inverses

Adding a `Power[Integer, Rational]` split that produces
`2^(1/3) * 3^(2/3)` from `18^(1/3)` triggered immediate infinite
recursion: the Times canonicalizer in `src/times.c` has a
"Generalized radical fusion" rule that re-combines
`Power[a, e_i] * Power[b, e_j]` into a single `Power` whenever one
exponent is an integer multiple of the other (k = ±1, ±2, ...). My
split's `Times[Power[2, 1/3], Power[3, 2/3]]` matched `k = 2` and
fused back to `Power[18, 1/3]`, which re-entered my split.

Lesson: when changing the canonical form on the Power side, you must
*also* relax the symmetric simplification on the Times side, or the
two rules pump against each other and recursion limit hits within a
handful of evaluator passes.

The fix in `times.c` was to gate the `|k| > 1` branch on
`gcd(base_i, base_j) > 1`. Same-prime cancellations
(`2^(1/3) * 8^(2/3) -> 4 * 2^(1/3)`,
`12^(1/3) * 2^(-2/3) -> 3^(1/3)`) still fuse because the GCD is
non-trivial; coprime-prime pairs with `|k| > 1` stay split (the new
canonical form).

## zero_test / PossibleZeroQ (2026-05-24)

### Mathilda's `numericalize` keeps `Rational[Real, Real]` un-collapsed

`N[1/10^30]` returns `Rational[1.0, 1.0e+30]` (a function with two Real
args) rather than a single `EXPR_REAL`. Helpers that assume "if it's
numeric, `is_rational(e, &n, &d)` extracts int64 components" silently
fail and treat the value as non-numeric. Always also accept the
`Rational[any-numeric, any-numeric]` shape and divide manually.

### Stage-3 sampling: `evaluate(sub)` collapses cancellation context

For Schwartz–Zippel substitution, *don't* call `evaluate` on the
substituted expression — the evaluator eagerly numericalizes (e.g.
`Sin[Complex[19, -16]]^2 + Cos[...]^2 - 1` → `Complex[0.078, -0.24]`),
discarding the `Plus` structure that the cancellation-aware threshold
needs. Pass the substituted-but-unevaluated form straight to
`decide_numeric`; its first numericalize rung will do the evaluation
while `magnitude_scale_at` still sees the original operand magnitudes.

### MPFR doesn't propagate through every numeric path

Mathilda's `Sin` / `Cos` of `Complex[Real, Real]` evaluates at machine
precision regardless of the requested MPFR precision — the result is a
double-precision number padded out to the printed digit count. A
naive ladder that tightens its threshold by 2^(-p/2) per rung will
spuriously declare "non-zero" because the residual never shrinks.
Detect this by checking whether the magnitude actually drops between
rungs (`m < prev_mag * 0.5`); if not, accept the prior verdict.

### `add_test(...)` in `tests/CMakeLists.txt` is a no-op

`tests/CMakeLists.txt` never calls `enable_testing()`, so `add_test`
lines are silently ignored. The project's test convention is to invoke
each `*_tests` binary directly, not via `ctest`.

## simp_factorial (2026-05-07)

### Mathilda's Factor changes behaviour inside Simplify

`builtin_factor` at `src/facpoly.c:2896` checks
`bool inside_simplify = (factor_memo_top() != NULL);` and uses a
**combined** num/den variable list (vs the **separate** lists used
outside). The combined-scope behaviour can refuse to factor a
denominator like `Factorial[n] + n*Factorial[n]` -> `Factorial[n]*(n+1)`
because the polynomial-in-`n` viewer treats `Factorial[n]` as a
non-factorable coefficient.

Workaround: `factor_memo_push(NULL)` around the Factor call to
force-disable the inside-Simplify branch for that one invocation,
then `factor_memo_pop()`. Direct user `Factor[a]` works because no
memo is active.

This is now documented in the `simp_factorial` source comments.

### Mathilda does NOT auto-coalesce `Power[a,-1] * Power[b,-1]`

Mathematica's evaluator combines `Times[Power[a, -1], Power[b, -1]]`
into `Power[Times[a, b], -1]`; Mathilda's evaluator does not. The
un-coalesced form scores higher under SimplifyCount than the
coalesced form (count 12 vs 9 on `1/(n*(n-1))`), so a factorial
rewrite that lands at a Times-of-inverses can lose the round-loop
tiebreak even though it is the canonical answer.

`simp_fact_combine_inverses` handles this manually: at every Times
node, partition children into "no `-1` power" vs "carries exponent
`-1`", coalesce the latter into a single `Power[Times[...], -1]`.
Conservative -- only exponent `-1` is collapsed, not arbitrary
negative exponents.

### `Together` expands polynomial denominators

Mathilda's `Together` returns `n/(Factorial[n] + n*Factorial[n])`, NOT
`n/(Factorial[n]*(n+1))`. The factored form has to be recovered via
a follow-up `Factor` (with the memo workaround above).

### simp_classify must route factorial inputs to the general pipeline

The rational / polynomial pipelines (`simp_pipeline_rational`,
`simp_pipeline_polynomial`) don't seed `FactorialRules`, so factorial
inputs that classified as `SHAPE_RATIONAL` would silently miss the
factorial rewrite. Added `if (contains_factorial(e)) return
SIMP_SHAPE_GENERAL;` to `simp_classify`.

### Force-take vs SimplifyCount

A factorial-free form often scores **higher** under SimplifyCount than
the factorial-bearing input (the input has fewer leaves). Without a
force-take, the round loop reverts to the input. The fix mirrors
LogExpRules / AssumptionRules: when the candidate strictly reduces the
factorial-atom count, force-take it as the new best regardless of
SimplifyCount tiebreak.

### Forward declarations across the simp.c monolith

`simp.c` is ~10K lines with a single-pass C99 compile, so a helper
defined after `simp_search` cannot be called from `simp_search` /
`transform_can_fire` without a forward decl. Putting the forward
decls right above `SIMP_TRANSFORMS[]` (the earliest place they're
needed) keeps the cluster discoverable.

## ASSERT() elides its argument under Release / NDEBUG

`tests/test_utils.h` has `#define ASSERT(cond) assert(cond)`. The
project's CMake `Release` build (the default) defines `-DNDEBUG`, so
`assert(cond)` becomes `((void)0)` — and the **expression `cond` is
not evaluated**.

Placing a side-effecting call inside `ASSERT` will silently skip the
call in Release builds. Symptom seen 2026-05-07: `test_qaupoly_*`
tests crashed in cleanup because

```c
ASSERT(qaupoly_divrem(a, b, &q, &r));   // evaluated only in Debug
qaupoly_free(q);                         // q is uninitialized in Release
```

The fix is the standard pattern used by `test_zupoly.c`:

```c
bool ok = qaupoly_divrem(a, b, &q, &r);
ASSERT(ok);
qaupoly_free(q);
```

Or override `ASSERT` at the top of the test file to always evaluate
its argument (the trick `test_zupoly.c` uses):

```c
#undef ASSERT
#define ASSERT(cond) do { if (!(cond)) { fprintf(stderr, "FAIL: %s\n", #cond); exit(1); } } while (0)
```

When auditing other test files, look for `ASSERT(funcname(...))`
where `funcname` allocates / mutates / writes via output-pointer.
Pure predicate checks (`ASSERT(qa_eq(a, b))`, `ASSERT(p->deg == 1)`)
are safe to elide in Release because they only weaken the test, not
break setup.

## Numeric helpers must accept BigInt-backed Rationals (2026-05-09)

`add_numbers` (plus.c) and `multiply_numbers` (times.c) had a fast
path for `Rational[Integer, Integer]` but no fallback when the
numerator or denominator was already an `EXPR_BIGINT`.  The helpers
would then hit `return NULL`, and the callers in `builtin_plus` /
`builtin_times` blindly fed that into `is_overflow()` and crashed.

This was latent for years and only surfaced when the rational-
function integration corpus exercised resultant computations
whose intermediate coefficients overflowed 64 bits.

Lesson: every numeric helper that branches on operand type must
treat `Rational[<Integer-or-BigInt>, <Integer-or-BigInt>]` as a
single rational case.  The signature `is_rational(e, &n, &d)` with
int64-out-pointers is too narrow on its own — pair it with a
fall-through GMP path that recognises `Rational[BigInt, ...]` (and
the matching defensive NULL handling at every call site that does
`x = helper(...); is_overflow(x)`).

### Recurrence: the same int64 blindspot in the leaf numeric heads (2026-08-13)

The identical pattern resurfaced across a whole family of user-facing
heads: `Abs`/`Sign` (the reported case:
`Abs[-29043852094387/23409578234095283745029348750]` came back
unevaluated), `Re`/`Im`/`ReIm`/`Arg`, `Numerator`/`Denominator`, and —
via the shared comparator — `Min`/`Max`/`Sort`/`Median`/`Ordering`. Two
distinct failure modes from the one root: heads gated on `is_rational`
**declined** (returned `NULL`), while `expr_compare`'s double fallback
read a bignum rational as `0.0` and **misordered silently** — worse than
declining, because the wrong answer looks evaluated.

Reusable rules this reinforced:

- **Predicate:** use `is_rational_like` (bignum-aware), never
  `is_rational(e, NULL, NULL)`, whenever you only need "is this a
  rational?". They diverge exactly on the bignum case.
- **Sign:** `expr_numeric_sign` returns a bare `0` both for "zero" and
  "unrecognised", and until this fix it did not recurse into `Rational`
  components. Fixing it there fixed every caller. For an *exact* sign
  (e.g. `Arg`), read the sign — never `(double)n/d`, which underflows a
  tiny rational like `-1/10^400` to `0` and flips the answer.
- **Order:** for canonical comparison, cross-multiply the mpz
  components (denominators are canonically positive) rather than compare
  `get_numeric_value` doubles. A `list_numeric_cmp`/`lc_to_mpq` module
  already existed in list_common.c *precisely because* `expr_compare`
  was known-broken here — a local workaround is a signpost that the
  shared helper still needs the fix.
- **Fix at the shared root, not per-call.** `expr_numeric_sign`,
  `expr_compare`, `is_real_numeric`, `extract_num_den` are the choke
  points; touching them cleared ~10 heads at once.
- **Grep for the bug's shape, then PROBE.** 357 `is_rational(` sites is
  too many to triage by hand — build the binary and run the head over a
  genuine `Rational[Integer, BigInt]` (and make sure the test value does
  not accidentally reduce to an integer: `big/7` where `7 | big` becomes
  a BigInt, not a bignum rational, and hides the bug).
- **Fix leaks you touch in passing.** `leaks --atExit` on the probe
  found a 16-byte leak in `ReIm` — the `results` array was never freed
  after `expr_new_function` copied its pointers out (the sibling
  `is_complex` branch had the same latent leak). When you edit a
  function, run the leak checker over its path even if the leak predates
  you.

## Subresultant PRS over Q(α): Power[α, k/m] vs Times[α^q, Sqrt[α]] don't combine via Plus (2026-05-09)

When implementing Bronstein's subresultant PRS for Resultant, naive
`pseudo_rem` over a Q(α)[t] coefficient ring (with α a radical, e.g.
Sqrt[3]) blows up geometrically.  The chain element coefficients
should stay bounded — Bronstein's β-scaling keeps the chain in
D[x] — but our system's algebraic-number canonicalisation has a
subtle issue: `Sqrt[3]^3` auto-simplifies to `Power[3, 3/2]`, NOT
to `Times[3, Sqrt[3]]`, and `Plus` treats those as different terms
because they're structurally distinct.  So the same algebraic
value accumulates in many forms each chain step, doubling the
expression size every iteration.

`Together` recognizes the equivalence (it does its work in a
canonical-fraction representation), but is too slow to call
per-coefficient or even per-chain-step on big polynomial inputs.

Lesson: when an algorithm's correctness depends on
"algebraically-equal sub-expressions canonicalize identically,"
verify that condition holds in the host CAS for the specific
coefficient ring — and gate the algorithm out for rings where it
fails.  A conservative `subres_has_algebraic` predicate (anything
of shape `Power[X, Rational[a, b>1]]`) is enough to keep the new
fast path correct in practice while routing alg-number cases
through the existing matrix path.

The fundamental fix would be a proper Q(α) substrate (qaupoly
or similar) where coefficients are reduced modulo α's minimal
polynomial after every operation, but that's a much larger change.

## Recursion on tree size, not on "variables stripped" (2026-05-09)

`is_zero_poly` recurses by stripping one variable per descent
via `CoefficientList(expanded, vars[0])`.  The induction is
"polynomials in fewer variables are simpler," which holds only
when `vars[0]` is a real polynomial variable.  When
`collect_variables` returns an algebraic constant like `Sqrt[5]`
as `vars[0]` and the polynomial mixes several radicals,
`CoefficientList` does not actually strip anything and the
recursive call sees the same expression — unbounded recursion,
EXC_BAD_ACCESS at the next deep call site.

Lesson: any recursive simplification whose termination relies on
"each call sees a smaller subproblem" needs an explicit depth
bound when the smallness predicate (here: "fewer
non-numeric leaves") can be defeated by the pre-processing.
Pick a bound well above any genuine tree depth and bail out
conservatively (return the safe answer for the caller) when it
is exhausted.

## `exact_poly_div` field-vs-ring soundness (2026-05-10)

The `var_count == 0` base case in `exact_poly_div` (poly.c) used
to fall through to a symbolic `Times[A, Power[B, -1]]` for any
non-bigint pair, on the assumption that the coefficient ring is a
field. That assumption holds for Q and Q[i] but breaks the moment
a non-rational atom appears (Sqrt[2], Sqrt[3], ...): in
`Q[Sqrt[2], Sqrt[3], ...]` the divisor doesn't actually divide the
dividend, and the symbolic Times propagates a `Power[Plus, -1]` up
into intermediate polynomials. The downstream `PolynomialGCD` call
then runs multivariate Euclid on a rational input — that's the
case-13 Together hang.

Lesson: if a function is named "exact" division it must return
NULL on non-exactness. Returning a symbolic `Times[A, B^{-1}]` as
a "fallback" hides correctness bugs from callers and only ever
comes back as a hang or a wrong answer. Restrict the symbolic
fallback to the strict cases where it's actually exact (operands
in Q or Q[i]); for everything else, return NULL and let callers
choose what to do.

## Plus auto-distribute `Times[-1, Plus[…]]` (2026-05-10)

Mathilda's Plus auto-eval groups by `(coeff, base)`. When a Plus
arg is `Times[-1, Plus[A, B]]`, get_coeff_base returns
`(-1, Plus[A, B])` — but the OTHER args have bases `A`, `B`
(distinct from `Plus[A, B]`), so no cancellation fires. The
canonical Mathematica behaviour is to distribute the leading -1
into the inner Plus before grouping, so `a + b - (a + b)` reduces
to 0.

Lesson: when adding distribution rules to Plus, gate them on the
literal `-1` coefficient — distributing arbitrary `c·Plus[…]` into
the outer Plus would expand harmless products like `2 (a + b)`,
diverging from MMA's behaviour. The `-1` case is the cancellation-
enabling step; other coefficients stay as Times factors.

## exact_poly_div NULL contract: callers must check (2026-05-11)

`exact_poly_div` (`src/poly.c`) was tightened on 2026-05-10 to return
NULL when its operands are not in a field (anything beyond `Q` /
`Q[i]`, e.g. `Q[Sqrt[a]]`).  Several callers were not updated to
check for NULL; one in `heuristic_factor_impl` (`src/facpoly.c`)
fed the NULL straight into a recursive `heuristic_factor` call,
which dereferenced `P->type` and crashed `Simplify` on inputs like
`Simplify[(Sqrt[a] - Sqrt[a] x)/(2 Sqrt[a] + 2 Sqrt[a] x)]`.

Lesson: when a helper's contract changes from "always returns a
result" to "may return NULL on non-applicability", every existing
call site needs an audit.  `grep -n exact_poly_div src/` should be a
required step after that kind of soundness tightening.  Adding a
defensive `if (!P) return NULL;` at the top of
`heuristic_factor` is good belt-and-braces for any future callers
that forget.

## intrat: per-summand `c · piece` accumulator needs explicit Expand (2026-05-11)

After `intrat_integrate_summands` builds each Apart piece's integral
as `c_k · piece_int_k` (with `c_k` the constant from
`extractConstants`), the result accumulates as
`Plus[Log[x], Times[2, Plus[1/4 ArcTan[…], -1/8 Log[…]]], …]`.
Mathilda's `Times` has `ATTR_FLAT | ATTR_ORDERLESS | …` but NO
auto-distribution over `Plus`, so the literal `Times[2, Plus[…]]`
survives all the way to print.  Mathematica's
`IntegrateRational.m:99` calls `Collect[intlog // Expand, …, simproot]`
exactly to flatten this — we need the analogous Expand pass.

Lesson: when porting a Mathematica pipeline, every `// Expand` /
`Collect` / `// Distribute` in the source is load-bearing.  Don't
assume Mathilda's evaluator does the equivalent — it doesn't.  The
two cheap post-passes (`expr_expand` to distribute Times-over-Plus,
plus a Log-arg constant-stripper for `Log[c · p] -> Log[p]`) want to
run both BEFORE and AFTER `intrat_log_to_arctanh` so the log-pairing
rule sees fully-distributed sums.

## intrat: sign-pos-assumption can't decide `Sqrt[5] − 5 < 0` (2026-05-11)

`intrat_sign_pos_assumption` treats free symbols as positive reals
and walks Plus arg-by-arg; for `Plus[−5, 2 Sqrt[5]]` (one negative
constant, one positive radical) it bails to sign-unknown.  This
is correct for parametric inputs but blocks the closed-form
palindromic-quartic dispatch in `logtoreal_dispatch` and
`expand_palindromic_quartic_real`, where we routinely need to
decide inequalities like `((1 + Sqrt[5])/2)^2 − 4 < 0`.

Fix: a thin `intrat_numeric_sign(e)` helper that evaluates `N[e]`
and returns ±1 when the result is a definite-sign Real / Integer
(`|v| > 1e-12` deadzone for round-off).  Use it as a fallback
**only** when `intrat_sign_pos_assumption` returns 0; it preserves
parametric correctness (`N[Plus[a, …]]` with a symbolic doesn't
reduce to a number) while resolving radical-only inequalities.

Lesson: numeric evaluation is a legitimate fallback for sign
decisions when symbolic positive-walks bail.  The two-tier pattern
(symbolic-then-numeric) is the right structure: symbolic for
parametric soundness, numeric for closed-radical decidability.

## intrat: scaled-palindromic LRT Q breaks LogToReal substitution chain (2026-05-11)

For `1/(x^5 + 1)`, the LRT producer's Q-in-t is the *scaled*
palindromic `625 t^4 + 125 t^3 + 25 t^2 + 5 t + 1` (palindromic
under `u = 5 t`, not under `u = t`).  A first cut at the
scaled-palindromic case added a detector + factor-via-`u = r t`
substitution to `logtoreal_dispatch`; the math is right, but the
resulting `logtoreal_quadratic` calls hand
`subst_t(s, t, u_root + I v_root)` nested-radical complex values to
`split_re_im` / `LogToAtan`, and LogToAtan's polynomial-GCD
machinery wedges for 2+ minutes.

Workaround taken: restrict the `logtoreal_dispatch` palindromic
branch to the pure-palindromic case `r = 1` (cheap radicals after
substitution), AND in parallel add an `expand_palindromic_quartic_real`
hook inside `intrat_naive_log_part` that builds the real form
directly from `(a(α) / d'(α)) · Log[x − α] + (conj …)` for each
conjugate root pair — bypassing LogToReal / LogToAtan entirely.

Lesson: when porting a Mathematica routine that delegates to
`Solve` / `ToRadicals` / general factor-over-extension, the C port's
hand-coded substitution chain (LogToReal → split_re_im → LogToAtan)
has very different cost characteristics than Mathematica's.  Inputs
where the LRT Q has clean radicals can route through LogToReal;
inputs where the LRT Q's radicals get cubed / squared by the
substitution should be routed around it — handle palindromic /
cyclotomic structure at the NaiveLogPart layer (closer to the
integrand's d(x)) where the radicals stay shallow.

## intrat: narrow per-degree branches in logtoreal_dispatch leak RootSum at adjacent n (2026-05-11)

The first nth-root fix only handled `c_3 t^3 + c_0` and (via the
older Sophie-Germain shortcut) `c_4 t^4 + c_0` with `q < 0`.
User immediately surfaced nearby failures: `1/(b ± a x^n)` for
n ∈ {4-, 5-, 6±, 8+, 9+} all still leaked `RootSum`, because the
LRT-Q polynomials for those inputs were also sparse nth-root
forms with one degree-specific branch each that hadn't been
written.

**Why:** when a CAS-layer fix is required for a family
`P(c_1, …, c_k, n)` (here: `1/(b ± a x^n)` for varying n), the
fix must be parametric over the family member, not a single
hand-coded case.  Adjacent family members will be the next thing
the user tries.  Reinforces the existing "general algorithms"
memory: heuristics keyed on the literal failing input are not
fixes.

**How to apply:** when implementing a degree-n branch in a
dispatch, ask "what's special about this degree?".  If the answer
is "I'm only doing this degree because that's where the user's
report landed", that's the wrong unit of work — find the structure
that lets the routine extend to all n in the same closure step.
For the LRT nth-root case the structure is the standard
cyclotomic decomposition over R: enumerate angles, pair conjugates,
build quadratics with `Cos[k π / n]` coefficients.  One helper
(`logtoreal_nthroot_sparse`) handles all n ≥ 3 in ~140 lines.
Adjacent family members (different n, different sign of `−c_0/c_n`)
fall out for free.

## CRC integral rules: branch-correct forms (2026-05-15)

Trigger: 11 DIFF-NONZERO regressions in the CRC corpus, several of
which were "correct on the principal real branch but wrong as
expressions".  Classical CRC-table forms like
`∫Sqrt[1 + Cos[a x]] dx = (2 Sqrt[2]/a) Sin[a x/2]` reduce the
integrand's radical via `1 + Cos[a x] = 2 Cos²[a x/2]`, but the
resulting closed form's derivative is `Sqrt[2] Cos[a x/2]`, which
matches `|Cos[a x/2]|` (the actual `Sqrt[…]` value) only when
`Cos[a x/2] ≥ 0`.

**Why:** the `D[r, x] - integrand` corpus check evaluates the
diff under ordinary `Simplify`/numeric eval, which respects branch
choices — it does NOT do PowerExpand.  So a rule that
"folds the radical out" silently picks one branch and fails outside
it.  Symbolic-only verification hides this; numeric sampling
across the natural domain exposes it.

**How to apply:**

1. When writing a CRC-style rule that handles `Sqrt[trig identity]`,
   keep the integrand's radical literally in the antiderivative
   (e.g. `(2/a) Tan[a x/2] Sqrt[1 + Cos[a x]]` instead of `Sqrt[2]
   Sin[a x/2]`).  The two forms are equal on the principal branch,
   but only the first has a derivative that the simplifier can
   show equal to the integrand without PowerExpand.
2. Same trick for algebraic integrands: for `∫ Sqrt[(a+x)/(a-x)] dx`,
   the form `(x − a) Sqrt[(a+x)/(a-x)] + a ArcSin[x/a]` keeps the
   integrand intact in the antiderivative.
3. When a corpus runner uses numeric sampling, sample only inside
   the integrand's natural real domain — evaluate `N[integrand]` at
   each candidate point first, and skip the ones that come back
   complex / infinite / indeterminate.  Otherwise you get false
   positives at branch-cut sample points (e.g. `Sqrt[(1+x)/(1-x)]`
   at `x = 1.7`) that are not regressions, just samples outside the
   rule's natural domain.

## Pattern guards: missing FreeQ is silent corruption (2026-05-15)

Trigger: `1/x_ Power[b_. x_^2 + a_, -1/2]` was a top-of-file CRC
rule with NO `FreeQ` guard.  It matched
`1/(x Sqrt[a + b x + c x²])` with `b → c`, `a → (a + b x)`,
producing `-ArcTanh[Sqrt[a + b x + c x²]/Sqrt[a + b x]]/Sqrt[a + b x]`
— wrong on every quadratic-surd integrand, shadowing the correct
Formula 246 below it.

**Why:** unguarded `a_` matches *any* subexpression, including
ones that contain `x_`.  The default-coefficient `b_.` makes the
shadow even worse: it lets the pattern accept a Plus with the
"wrong" number of terms.  Subsequent rules never see the input.

**How to apply:** every `_.`/`_` pattern variable that names a
"constant" (in the sense of the surrounding formula's preconditions)
needs an explicit `FreeQ[{vars}, x]` guard — even rules at the very
top of the table, especially those that match an aggressive
super-pattern (Power with negative exponents, Plus with optional
coefficients, etc.).  When a CRC corpus run shows a closed-form
result with sub-expressions that *contain the integration variable*
in positions meant to be "constants", look for an unguarded
top-level pattern intercepting the dispatch.

## Pattern matcher: trust the repro over the task note (2026-05-16)

Trigger: `tasks/crc_corpus_2026-05-15.md` "Out-of-scope findings"
described an "underlying matcher gap on a + b x + c x² Plus patterns"
affecting ~80 CRC formulas.  When a user asked about the issue, I
quoted the note as authoritative.  The user immediately
disproved it with `MatchQ[2 + 3 x + 5 x^2, a_ + b_. x_ + c_. x_^2] ==
True`.  The actual gap was in the §3.5 DownValue dispatch filter:
held LHSs sit in parser-shape (`Power[Times[x_, Sqrt[...]], -1]`)
while runtime inputs arrive in evaluated-shape (`Times[Power[x,-1],
Power[Sqrt[...],-1]]`), and the filter's pointer-equal head compare
rejects the rule before `match()` runs.  Fixed by canonicalizing the
LHS at insertion time (`pattern_canonicalize` in `src/symtab.c`).

**Why:** task notes capture what the author *thought* the cause was
at the time, not necessarily the right cause.  "Out-of-scope" findings
are by definition unverified — the author didn't trace them to ground.
Quoting them carries that uncertainty forward, and a wrong root-cause
attribution wastes time on the wrong fix.

**How to apply:** when a task note names a root cause and the user
asks about it, run the smallest possible repro first — `MatchQ`,
`FullForm`, a one-line REPL test — and let the actual behaviour
correct or confirm the note.  Then update the note (or the
changelog) with the verified cause.  Especially for matcher /
dispatch / evaluator bugs, where the surface symptom and the
underlying mechanism often have nothing to do with each other.

## Memory ownership patterns (2026-05-16)

### evaluate() and expr_expand() do NOT consume their input

Both `evaluate(e)` and `expr_expand(e)` start with an internal
`expr_copy(e)` (refcount++) and return a fresh result; the caller
still owns `e` and must free it.  The leak-bait pattern is:

```c
Expr* x = evaluate(internal_times(...));      // temp leaks
Expr* y = expr_expand(internal_power(...));   // temp leaks
foo->slot = evaluate(expr_new_function(...)); // temp leaks
```

The fresh `internal_X(...)` / `expr_new_function(...)` result has
nowhere to go — no variable, no free.  Fix either by introducing a
local, calling, then freeing, or by using a wrapper that consumes:
`eval_and_free(e)` from `src/eval.h` does this for `evaluate`; for
`expr_expand`, `intrat.c` has a `expand_and_free` helper.

**Why:** Found while fixing valgrind leaks in Integrate`RischNorman
/ BronsteinRational unit tests (May 2026).  Multiple modules
(`intrischnorman.c`, `intrat.c`, `symtab.c`, `deriv.c`) had this
pattern in wrappers like `eval_expand`/`eval_cancel`/etc. that
themselves called `expr_copy(f)` internally — meaning callers also
had to free `f` separately, which they often forgot for fresh
temps.  The eval_* wrappers in `intrischnorman.c` were converted to
take ownership of their argument; that single contract change
eliminated 70+ leak sites.

**How to apply:** when reviewing a new helper that wraps
`evaluate` or `expr_expand`, decide explicitly whether it consumes
or borrows.  If it borrows, every call site passing a fresh temp is
a latent leak.  Prefer the consuming contract (less code at call
sites, no leak risk).  When a callee both copies internally AND the
caller never references the input again, drop the redundant copy.

### expr_new_function memcpys args but leaves the array to caller

`expr_new_function(head, args, count)` allocates its own backing
store and `memcpy`s the `args[]` slot pointers in.  The new
function "owns" the referenced Expr*s (they're decremented when it
frees), but the **`args` malloc itself** is still the caller's —
must be `free`'d if heap-allocated.  Stack/compound literal `args`
arrays are fine.

**Why:** Found two leak sites with this exact bug:
- `src/context.c:context_path_as_list` — `malloc`'d args, passed to
  `expr_new_function`, never `free`'d.  Leaked once per process.
- `src/intrat.c:intrat_apart_list` — same shape, leaked once per
  call.

**How to apply:** any `Expr** args = malloc(...); ... expr_new_function(h, args, n)`
must have a matching `free(args)` after the call (NOT `expr_free` —
that would double-decrement the slots).

### upoly_div_rem_mod overwrites *out_r unconditionally

`upoly_div_rem_mod(a, b, mod, &q, &r)` writes to `*r` without
freeing whatever it pointed to.  Most call sites pass an
uninitialized local or freshly-freed slot, so this works.  But one
site in `cz_ddf` passed `&x_pow_p` while `x_pow_p` still held a
live UPoly — leaking it.

**Why:** Out-param contracts are easy to get wrong when the slot
is shared across loop iterations.  Found via valgrind during the
May 2026 leak hunt.

**How to apply:** when a helper assigns through an out-param
pointer, ensure the slot is empty (NULL or just-freed) before the
call; or use a fresh local and assign after.

### Module does not substitute locals into HoldAll bodies (Table, etc.)

`Module[{lu = ...}, Table[lu[[i, j]], {i, n}, {j, n}]]` leaves the
inner `lu` references as the literal symbol `lu` — Mathilda's
`Module` does not propagate its renaming into Hold-* arguments of
nested calls.  `Block[{lu = ...}, Table[lu[[i, j]], ...]]` works
correctly because `Block` uses dynamic scoping (the symbol's
existing value is temporarily replaced).

**Why:** Found writing the LUDecomposition unit tests
(2026-05-22); `Module`'s scoping rule did not reach into
`Table[..., {i, n}]`, so the `lu` in the body printed as a free
symbol.

**How to apply:** for tests / scripts that want to bind local
matrix data and then iterate over it with `Table`, `Sum`, `Map`,
etc., use `Block` rather than `Module`.

### Iteration variables in Table can collide with symbolic matrix entries

`Table[If[i > j, lu[[i, j]], 0], {i, n}, {j, n}]` applied to a
matrix `{{a, b, c}, {d, e, f}, {g, h, i}}` silently corrupts the
result: the `i` from the matrix takes precedence in the `If`
condition (or in the indexing expression), giving wrong output
without any error.

**Why:** Found writing the LUDecomposition symbolic test for
`{{a, b, c}, {d, e, f}, {g, h, i}}` — the iteration variable `i`
clashed with the matrix entry `i`, and the residual identity
check failed with `{0, 0, -3 + i}` instead of all zeros.

**How to apply:** when a `Table` (or any iterator) is going to
operate over general symbolic data, use iteration variables that
are unlikely to appear in the data — `ii`, `jj`, `kk`, or
`Module[{i}, Table[..., {i, n}]]`.

## Integration by parts for unknown functions (Roach §1.7) — 2026-06-06

**Lesson 1 — zero-test a rational difference with `Cancel[Together[Expand[...]]]`,
not Expand or Together alone.** The unknown-function integrator's linear check
and residual (`newI`) must collapse mathematically-zero expressions to literal
`0`. `Expand` alone fails on different-denominator fractions (e.g.
`1/(1+(g'/f)^2)` vs `1/(f^2+g'^2)` from an ArcTan derivative); `Together`/`Cancel`
alone fail to combine syntactically-distinct-but-equal *products* like
`g(1+x^2)` vs `(g + g x^2)`. Only all three passes together are reliable. A bug
where `(1+x^2)` coefficients failed while `x^2` worked traced exactly to a
`canon` that omitted `Expand`.

**Why:** `Together`/`Cancel` operate on fraction structure (common denominator,
cancel common factors) but do not distribute a sum factor over a product;
`Expand` does the distribution but cannot merge fractions over a common
denominator. They are complementary, not redundant.

**Lesson 2 — never split an integrable sum into term-by-term integrals.** A
residual like `f'[x]g'[x] + f[x]g''[x]` is the exact derivative `(f g')'` and
integrates cleanly *as a whole*, but its individual terms (`f'g'`) have no
closed form and send integration-by-parts into an infinite cycle
(`∫f'g' = fg' - ∫fg''`, `∫fg'' = fg' - ∫f'g'`, …). Hand the whole residual back
to the integrator; only factor out genuine `x`-free constants from a *single*
term for cosmetics. Splitting caused a segfault (a NULL function-arg built from
the runaway recursion).

**How to apply:** any by-parts / linearity engine that recurses through a global
`Integrate` must (a) keep sums intact across the hand-off, and (b) carry a
canonical-form cycle guard (stack of in-flight integrands compared with
`expr_eq` after `Cancel[Together[Expand[...]]]`) so genuinely non-elementary
inputs terminate unevaluated instead of looping.

---

## Polynomial-ideal frameworks: fix the *boundary*, don't change the generator (2026-06-09)

**Context.** `Integrate[Sqrt[Cot[x]], x]` threw `Power::infy` (1/0) where the
symmetric `Sqrt[Tan[x]]` worked. Root cause in `src/simp/trigrat.c`: a radical
`Sqrt[g]` is carried as `l` with `l^2 = g`; for `Cot = Cos/Sin = c·s^(-1)` the
radicand is rational with the *odd* generator `s` in its denominator, so
reducing `l^2` injects `s^(-1)`, and the conjugate `den|_{s->0}` evaluates
`Power[0,-1]`. (`Tan = s/c` escaped: its inverse generator is the *even* `c`,
never substitute-zeroed.)

**Correction from user.** My first fix normalised the radicand globally via
`Sqrt[N/D] = Sqrt[N D]/D` (so `l^2 = N·D` is always polynomial). It removed the
crash but made the case **~20× slower** — `l^2 = c·s` (degree 2) instead of the
natural `c/s` raises every downstream `Together`/`Cancel` degree. User caught the
hang.

**Lesson.** In a polynomial-ideal reduction (Gröbner-like normal forms,
conjugate rationalisation), changing the generator's defining relation to dodge a
degenerate boundary case usually inflates degree and tanks performance across the
*whole* pipeline. Prefer a **local, conditionally-triggered repair at the exact
boundary** that misbehaves. Here: keep the natural low-degree `l^2 = g`, and just
before the conjugate substitute-zero, clear inverse powers of the generator being
zeroed (`tr_has_neg_sgen_power` / `tr_clear_neg_sgen`: recombine → re-split →
re-reduce). Gate the trigger narrowly (odd-generator inverse powers only) so the
already-working path (`Tan`, `c^(-1)`) stays byte-for-byte unchanged and pays
nothing.

**How to apply.** When a symmetric pair (A works, B crashes) diverges inside a
canonical-form engine, find the *single* operation that assumes a precondition B
violates (here: "den is polynomial in the var being cleared"), and restore that
precondition in place — don't re-architect the representation both cases share.
Verify the fast case is untouched (diff its output/timing) and the slow case
matches the fast one's cost.

---

## DerivativeDivides hang: a loop guard must fix *termination* AND *cost* (2026-06-09)

**Symptom.** `Integrate[x Sin[x^2], x]` hung. The reduced sub-integral
`Integrate[Sin[u]/2, u]` re-enters the *full* derivative-divides stage; each
level mints a fresh substitution variable, so overlapping branches regenerate
the same integrand and fan out exponentially with the expensive Eliminate/Solve
search at every node.

**Correction from user (twice).** (1) My first instinct — gate the Eliminate
search off on recursive calls — was rejected: "we still should try
derivative-divides on recursive calls, but guard against infinite loops by
checking the current integrand against previous ones." So I built an **integrand
memo** (canonicalise by renaming the integration var to a fixed sentinel so
gensym'd duplicates compare equal; short-circuit anything seen in this descent).
(2) The memo *terminated* but left a 7–18 s near-hang — it bounds the *count* of
nodes but not the ~0.1–1 s cost of Eliminate at each. I surfaced the data and
the user then chose memo **+** restricting the heavyweight Eliminate/Solve search
to the outermost call (direct derivative-divides still runs recursively).

**Lesson.** "Stop the infinite loop" ≠ "make it usable." A memo/cycle guard on a
recursive symbolic routine restores *termination* but does nothing for a heavy
per-node cost — a bounded-but-exponential-work tree still reads as a hang.
Always **measure wall-clock after the guard**, not just "does it return." When a
correctness guard isn't enough, the lever is usually to confine the *expensive*
strategy to where it pays off (here: the heavyweight Eliminate search only earns
its keep on the original integrand; reduced sub-integrals are finished cheaply by
the rest of the cascade).

**How to apply.** Before declaring a hang fixed: (a) confirm it terminates, then
(b) time the actual user-facing case and compare against a known-fast sibling
(`Integrate[Sqrt[Tan[x]], x]` here). If still slow, separate the two failure
modes — *non-termination* (fix with a memo/cycle guard) vs *too-much-work* (fix
by scoping the costly stage) — and address both. When the user has stated a
preferred mechanism that you find insufficient, implement it faithfully, then
present before/after numbers and let them choose the augmentation rather than
silently overriding.

## Fix the root cause, not a cap (Gamma[201/2] / LogGamma, 2026-06-09)

When an exact path delegates to another builtin (LogGamma's half-integer path
called `Gamma`, which calls `Factorial`), do NOT assume the delegate is correct
across the full input range. `Factorial` of a half-integer built the odd double
factorial and `2^k` denominator in `int64_t` and silently overflowed past
~`37/2`, so `Gamma[201/2]` returned garbage and LogGamma inherited it.

My first instinct was to *cap* LogGamma's exact path to a "safe" magnitude and
fall through above it. The user's correction ("We must fix this bug:
Gamma[201/2]") was right: cap = papering over a real overflow that also breaks
`Gamma`/`Factorial` directly. The fix was to rebuild the coefficient in GMP
(`mpz` + `mpz_pair_to_rational_expr`). **Pattern:** if a "safe range" cap is
hiding a defect in a shared primitive, fix the primitive — a silent-wrong-value
bug in a building block is worse and more widely felt than the symptom you hit.
Verify big exact values with folding identities (functional equation,
reflection) so the test asserts a clean result instead of a giant literal.

## Integrate cascade ordering: deterministic domain-specific methods go FIRST (2026-06-09)

While adding the Jeffrey–Rich Weierstrass integrator I first placed it *after*
`DerivativeDivides` (after the radical-substitution stages, before Risch). The
user corrected: a domain-specific algorithm that is **guaranteed to succeed and
is correct by construction** (no differentiate-back verification needed) should
run *ahead* of the search-and-verify methods (`DerivativeDivides`'
Eliminate/Solve branch search) and ahead of `RischNorman` (whose complex-log
forms for trig rationals are ugly/discontinuous). **Pattern:** order the
`Integrate` cascade by *(a)* confidence — methods that close deterministically
for their domain before heuristic/search methods — then *(b)* output quality
(continuous real forms before complex-log forms). Cheap, precise gating
(`wj_has_kernel_in_denominator`, kernel detection) keeps an early stage from
clobbering integrands other stages handle more cleanly.

## TrigExpand pre-pass for trig/hyperbolic substitution integrators (2026-06-09)

The Weierstrass detector requires every kernel argument to be the bare variable
`x`, so `Cosh[x] Cosh[2 x]` (multiple angle) and `Sin[x + 1]` (sum angle) failed
detection. The user pointed out `TrigExpand` rewrites those into kernels of the
bare `x` (`Cosh[x] Cosh[2 x] // TrigExpand` = `Cosh[x]^3 + Cosh[x] Sinh[x]^2`).
**Pattern:** for any method keyed on "kernel of the bare variable", try the
integrand verbatim first (fast common path), then retry on `TrigExpand[f]` only
on failure. `TrigExpand` leaves single-angle kernels untouched (so the verbatim
path and clean rational denominators are unaffected) and reduces multiple/sum
angles — exactly the normalisation these substitutions need.

## Verify Tan[x/2]-rational antiderivatives with PossibleZeroQ, not Simplify (2026-06-09)

The test predicate `Simplify[D[Integrate[f,x] /. Floor[_]->0, x] - f] === 0`
times out on integrands whose antiderivative carries `Tan[x/2]^3` (e.g.
`1/(1 + Sin[x]^2)`): the residue is a deep nest of half-angle rationals that
defeats `Simplify`. `PossibleZeroQ[...]` (the numeric two-phase sampler) returns
`True` instantly and is the right correctness oracle for these. (Strip the
secular `Floor` term first with `/. Floor[_] -> 0`, since its symbolic `D` is
`Derivative[1][Floor]`, not 0.)

## 2026-06-14 — Rewriting a numerical engine: prefer hybrid over wholesale replacement

Context: fixing 3 NSum deficiencies. Planned to *replace* symbolic Euler–Maclaurin
derivatives with numerical contour derivatives. That broke things the original did
fine (contour is fragile for geometric/oscillatory summands; an over-broad
"black-box → never EM" rule killed valid nested EM and a passing multidim test).

Lessons:
- **Make the new path a SUPERSET, not a replacement.** The robust design kept
  symbolic D as primary (byte-identical to original for simple summands → zero
  regressions) and used the new mechanism only where the old one fails (composite
  summands that balloon). When a rewrite "fixes case A but regresses B", the answer
  is usually a hybrid keyed on the property that distinguishes A from B.
- **Validate a "fix" against the EXISTING test suite early, not just the target
  case.** I confirmed the target (Log WP35) before running `nsum_tests`; the suite
  caught `(-5)^i/i!`, the multidim cases, and a forced-CVZ peaked case I'd have
  missed. Run the affected `*_tests` binary after each behavioural change.
- **Adding per-call work can amplify a PRE-EXISTING leak.** NSum's evaluator leaks
  a GMP rational per summand eval (present on `main`). My far-tail ladder (16
  evals/profile) and an extra oscillatory-probe eval doubled multidim valgrind
  blocks. Fix was to not add evals (skip ladder on monotone heads; read signs from
  existing head terms), not to chase the shared-evaluator leak. Always valgrind a
  representative input against the ORIGINAL binary to separate your delta from
  baseline noise (file-swap `git show HEAD:path`, not `git stash`).
- **MPFR convergence gates must sit ABOVE the roundoff floor.** Setting a DE-quad
  reltol *below* achievable precision means it never trips → refines to a
  catastrophic node count (looked like a hang). Scale reltol to `target-2` digits.

## NIntegrate: a "new method" must be named & listed (2026-06-14)
- When a fix adds a genuinely new quadrature *strategy* (not just a tweak),
  expose it as a named `Method -> "..."` string AND list it in the docstring +
  docs/spec method table — the user explicitly requires this. Wire it in
  `ni_method_from_string` + `ni_method_implemented`, give it a forced path, and
  keep it as an `Automatic` fallback too. (Added `"OscillatorySingularity"`.)
- **A multi-method dispatcher's selection is only as honest as each method's
  conv/err.** The osc finite path returned `conv=true, abserr=0` unconditionally;
  AUTO then preferred its garbage over correct non-converged estimates. Any
  method that competes via `ni_consider` MUST report a real error estimate.
- **An exponential endpoint map x=a±(b−a)e^{−t} samples the singular endpoint by
  rounding**, not just underflow: for end≠0, `1 − tiny == 1` → 1/0. Gate the
  sample on `mapped_abscissa == endpoint`, not on Jacobian underflow alone.
- **The wrong mirror of an endpoint transform converges to a wrong value.** EXP_HI
  on a left-singular integrand samples the (undamped) left singularity at t=0.
  Only transform a *detected-singular* endpoint; never blindly try both.
- **Between-the-zeros marchers need an adaptive step** (sized from the last gap),
  not a fixed half-period — otherwise an accelerating chirp leaps over lobes.

## Post-integration normalisation (intsimp_finalize, 2026-06-15)
- **Result-cleanup passes must respect the verifier's assumptions.** The
  intrat corpus checks `Cancel[Together[Expand[D[result,x]-f]]] == 0` WITHOUT
  assuming free symbols positive. A cleanup that rewrites an x-free constant
  under a positivity assumption (`(1/a)^(1/3) -> a^(-1/3)`, or PowerExpand on a
  negative/complex numeric base like `(-3)^(1/2)`) changes the constant's value
  and the differentiate-back no longer cancels. Scope such rewrites to
  positive bases AND to the result class that actually needs them
  (radical-bearing antiderivatives) — never blanket-apply to all Integrate
  output.
- **Never re-`evaluate()` an integration result that still contains a nested
  `Integrate[...]`.** It re-enters `builtin_integrate` and blows the 1024
  recursion limit → segfault. Guard with a contains-Integrate tree-walk.
- **ArcTan/ArcTanh oddness will undo a hand-rolled sign pull.** Building
  `Times[-1, ArcTan[Times[-1, negPlus]]]` collapses straight back: ArcTan pulls
  the inner `-1` out again. `Expand` the negation into a genuinely positive
  `Plus` before wrapping, so the argument has no leading `-1` to re-pull.
- **The macOS valgrind baseline is 12,800 B / 400 blocks** (dyld/Accelerate);
  grep leak stacks for your own source frames rather than trusting the total.

## Multi-generator radical simplification (simp_radical_rational, 2026-06-15)
- **Reduce before you rationalise.** Combining a multi-radical rational gives a
  big `P/Q` in the generators. Reduce `P` and `Q` modulo the relation ideal
  (`PolynomialRemainder`) FIRST — they shrink dramatically — then rationalise the
  denominator with `PolynomialExtendedGCD`. Rationalising the *un-reduced*
  numerator (`Expand[P*u]`) detonates the multivariate GCD: in dev this left
  three `./Mathilda` processes pegged at 100% CPU for minutes (kill specific PIDs;
  never broad `pkill -f Mathilda` — it also kills the user's REPL). This is the
  "Simplify multi-generator explosion" wall in action.
- **Plain `Cancel` cannot use the generator relation.** After reducing mod
  `{t^3 - (a+b x)}`, `Cancel[P/Q]` still leaves a relation-dependent common factor
  (`s^2 + s t + t^2`) because multivariate GCD treats `s,t,a,b,x` as independent.
  Clear the generators from the denominator via the extended-GCD/norm
  (`PolynomialExtendedGCD[Q, rel, g]`) instead — that's what actually collapses it.
- **FRAMING-2 relations only work when bases nest.** Substituting every base
  (incl. the bare symbol `a -> s^3`) eliminates the symbol; the relation for the
  outer base `t^3 = a+b x` becomes `t^3 = s^3 + b x` (good — `s,b,x` survive). But
  for *independent* bases (e.g. `a^(1/3)` and `(a+b x)^(1/3)` with no other
  occurrence of `a,b,x`), the free vars vanish into the generators and no relation
  can be expressed in the ring. Guard each relation by ring-symbol membership and
  drop the unusable ones; the strict score gate then returns NULL (no regression).
- **Prove a test FAIL is pre-existing by neutralising the new hook, not by
  `git stash`.** New untracked files make `git stash push -- <paths>` abort, and
  `main` already carries a stray stash. Instead replace the new call with
  `Expr* rr = NULL;`, rebuild just the affected `*_tests`, and confirm the same
  FAIL count; then restore. (Did this for the 2 `Sqrt[x^2+6]`/`Sqrt[6]`
  `simplify_tests` soft-asserts — n=1 symbolic base, so the pass is inert.)
- **Corpus `*_tests` binaries load their `.m` via `../`-relative paths.** Run
  `fullsimplify_corpus_tests`/`crc_corpus_tests`/`intrat_corpus_tests` from
  `tests/build/` (so `../` -> `tests/`, where all the corpus `.m` files now
  live). A "could not load … as a List" failure is a cwd issue, not a result
  DIFF.

## PossibleZeroQ false-zeros masquerade as integrator/algorithm bugs (2026-06-30)
- **Symptom**: `Integrate[(1-x^3)^(1/3)/x, x, Method->"GoursatAlgebraic"]` (and
  similar cube-root cases) silently declined, looking like a Goursat descent bug.
- **Actual cause**: two bugs in `zero_test.c`'s Schwartz–Zippel sampler made
  `PossibleZeroQ` return `True` for genuine non-zeros with an algebraic constant
  (radical / root of unity) times a free variable. The Goursat descent gates each
  eigenpiece with `is_zero` (`integ_backsub`), so a false-zero collapsed the
  answer to `0` → differentiate-back guard rejected it → decline.
  1. Samples clustered near 0 (`|n|≤64`, `d≤2^16` → `|val|≪1`); a `u^3` term
     vanished below the operand scale. Fix: bound `|sample| ≥ 1`.
  2. `magnitude_scale` scored `Power[denom,-1]` as `denom` (used `|exp|`), wildly
     inflating the cancellation-threshold scale. Fix: use the SIGNED exponent.
- **Lesson**: when a high-level algorithm (Integrate/Simplify/Solve) inexplicably
  declines or returns 0 on an input that is provably correct, suspect
  `PossibleZeroQ` FIRST. Reproduce the exact sub-expression the algorithm tests
  (instrument the gate, print it) and call `PossibleZeroQ` on it directly. A
  *variable-name-dependent* (flaky) verdict is a tell-tale of a sampler/seed bug.
- **Lesson**: a Goursat decline is not proof of non-elementarity. Verify the
  eigenprojection numerically (it's evaluate-only, reliable) before concluding.
  The ω-character criterion `H1==0` (cube) genuinely fails for `F` with a pole at
  a non-ramification point (e.g. `1/(x(1-x^2)^(1/3))`): that integral is
  elementary via Chebyshev's binomial mechanism, NOT the Goursat reduction — the
  WL reference `CubicRootElementaryQ` rejects it too. Hand-derived
  `H1 = -2(-4)^(-1/3) z/(1+z^3) ≠ 0` confirms it's inherent, not a code bug.

## Integrate hang on symbolic-exponent integrands (2026-07-09)
- **Symptom**: `Integrate[x^(k-1)(1-x)^(l-1),{x,0,1}]` (and indefinite
  `Integrate[x^k+x^(k-1),x]`, `Integrate[x^(k-1)(1-x),x]`) hung forever.
- **Root cause**: an integrand with a symbolic-exponent power of x (`x^k`,
  `x^(k-1)`) reaches `Together`/`Cancel` → `PolynomialGCD`, which treats the
  symbolic powers as independent polynomial generators and blows the
  pseudo-remainder sequence up (unbounded). Two entry points hit it: the
  rational-integration classifier `is_rational_in` (its `Together` *probe*, before
  BronsteinRational even runs) and the derivative-divides quotient
  `cancel_together`. `sample <pid>` pinpointed `pseudo_rem`/`poly_gcd_internal`.
- **Fix**: decline these Together-backed paths structurally, up front — a
  `Power[b,e]` with `b` depending on x and non-numeric `e` (`expr_is_numeric_like`
  rejects it) is provably not rational in x and never a productive u-substitution
  kernel. Guards: `has_symbolic_power_in` (integrate.c `try_rational`),
  `has_symbolic_power_of` (integrate_derivdivides.c `dd_core`).
- **Lesson**: when Integrate/Simplify/Together *hangs* (not wrong-answer), it is
  almost always PolynomialGCD/pseudo-remainder on symbolic exponents (see also
  `together_layer4_design.md`, the a^i Together hang). Use macOS `sample <pid> 2`
  on the live process to get the loop; the fix belongs at the *classifier gate*
  (reject before the expensive probe), not inside PolynomialGCD.
- **Process**: `./Mathilda` in pipe mode (non-tty) speaks NDJSON, not bare exprs —
  drive it with `{"id":1,"expr":"..."}` + `{"type":"quit"}`, and beware `| head -1`
  masking the real exit code (use `${PIPESTATUS}` / capture then grep).

## Completeness over aesthetics: don't gate out correct results (2026-07-10)

- **Correction**: For `Integrate\`RischTranscendental`, I added a `FreeQ[_, I]` gate that
  DECLINED `Tan[x]`/`Tanh[x]` because their coupled-hyperexponential answer, via
  the complex substitution `u = I x`, came out I-laden (`I x - Log[1 + E^(2 I x)]`
  `= -Log[Cos[x]]`) and no simplifier reduced it to real form. The user's rule:
  **favour completeness — return the correct antiderivative even when unsimplified,
  and FLAG the case as a `Simplify` improvement opportunity** rather than silently
  declining it.
- **Rule for myself**: a Risch/integration branch that is correct by construction
  must NOT be suppressed just because the output isn't in the prettiest form. If
  the answer is correct (diff-back 0 / SolveAlways-certified), ship it. Record the
  un-simplified shapes as explicit known-gaps (code comment + changelog +
  docs "Simplify improvement opportunity"), so the aesthetic fix can be done in
  `Simplify`, not by dropping capability from the integrator.

## Generalizing an RDE/ansatz solver: gate on genuine rational functions (2026-07-11)

- **Bug I introduced & fixed**: extending the base Risch-DE solver `rt_solve_rde`
  to rational exponents (Phase C, `E^(1/x)`) via a `q = h/Denominator[p]` ansatz, I
  routed every non-polynomial `p` to it. But `rt_exp_poly_case` passes the
  exponential's *coefficient* as `p` — for raw `E^x Sin[x]`, `p = Sin[x]`
  (transcendental). `SolveAlways` then certified a spurious `q = 0`, so
  `Integrate[E^x Sin[x]]` wrongly returned `0` (broke every multi-kernel test).
- **Rule for myself**: when a `SolveAlways`/denominator-theorem ansatz is fed a
  coefficient that may be transcendental, GATE it: require `p` (and `u'`) to be a
  genuine rational function of `x` — `PolynomialQ` on both `Numerator` and
  `Denominator` of `Together[·]`. A transcendental kernel (Sin, Log, another exp)
  must be rejected so the integrand falls through to the case that actually models
  it (expsum / trig front-end), never certified against a truncated ansatz.
- **Build gotcha**: after editing a `src/*.c` that the cmake test binary compiles
  via `COMMON_SRC`, a bare `make` (top-level) and `cmake --build` can run a STALE
  object if a `git stash`/`pop` reordered mtimes — I chased a phantom regression
  from a stale binary. `touch src/<file>.c` (or clean) before trusting test output.

## Eliminate inverse-substitution: don't intercept what the forward pass owns (2026-07-11)
When adding a new pre-pass that keys off a function head, check whether an
existing pass already handles that head *better*. The inverse-function
substitution pass initially included `Log`, which regressed `test_log_power`:
`u==Log[x]` got rewritten to `x->E^M` (a main-variable exponential the Groebner
atomiser can't decompose -> spurious nlin), whereas the pre-existing forward
exp/log algebraisation resolved `Log[x^n] -> n Log[x]` cleanly. Rule: a new
head-triggered transform must be disjoint from existing ones, or measurably
better on their cases. Always run the *existing* target test binary before
declaring done.

## No arbitrary caps / hacks in decision procedures (2026-07-11)
User reaction to shipping a Risch field-RDE degree bound behind an arbitrary
`if(d>5)d=5` cap (and a leftover `nmono<=128` ceiling): "Mathilda should be hack
free! The RDE solver should work for all degrees." A magic-constant degree cap in a
*decision procedure* is not an acceptable "increment" — it silently rejects valid
integrals. Rule: never introduce or leave a magic-number degree cap / resource
ceiling in the Risch (or any decision-procedure) code. Derive the bound from the
problem (here Bronstein RdeBoundDegree: leading-degree balance, monomial-type-aware —
log/x lower degree under D, exp preserves it), shared in a documented helper, with NO
ceiling. Correctness is already guaranteed by SolveAlways-certification + diff-back, so
the bound only affects completeness — which is exactly why it must be principled, not
capped. When a whole family of ansatz sites shares the same hack pattern, say so and
clean them all (or scope explicitly), don't leave siblings capped.

## Pattern rules can't re-use a var nonlinearly (a_^2) — bind linearly, Sqrt on RHS (2026-07-11)
Adding inverse-hyperbolic analogs to the CRC integral table, I first mirrored the
existing trig rules verbatim, e.g. `IntegrateTable[ArcSinh[a_. x_]/Sqrt[1 + a_^2 x_^2]]`.
These NEVER fired — and neither did the trig originals (453–458) they copied. I called it
a "matcher bug"; the user corrected me twice: "That's not a matcher bug, you need to match
to a_ and use Sqrt[a_] on the RHS of the rule," then "All rules in the table should be
updated in this way to fix this issue." Root cause: a pattern that binds `a_` from the
numerator (`ArcSinh[a_. x_]`, a_=2) and then writes `a_^2` in the denominator asks the
matcher to confirm `2^2 == 4` — it does NOT evaluate/invert pattern-var powers, so the
rule silently fails to match (except the trivial a=1 case via the optional default). The
rules "passed" in normal `Integrate` only because the general cascade (DerivativeDivides /
Risch) solved them by another route; through `Method -> "CRCTable"` they were dead.
Fix (apply to EVERY rule with this shape): bind the *quadratic* coefficient linearly as
`a_` using `c_ + a_. x_^2` (the `c_ +` form is required — `1 - a_ x_^2` won't bind the
coefficient because of sign fusion; `c_ + a_. x_^2` binds c=1, a=-4 cleanly), pin the
constant with a `Condition` (`c === 1`), link the numerator coefficient `b_` with
`a === ±b^2`, and recover the linear coefficient as `Sqrt[±a]` on the RHS. For x^n
recurrences use the optional exponent `x_^n_.` so bare `x` (n=1) matches and odd powers
bottom out (the n=1 recurrence term vanishes since its coefficient is n-1=0, and
`0*IntegrateTable[…] -> 0`). Rule: when a table rule "doesn't fire," first check whether the
pattern re-uses a bound variable under a nonlinear op (`a_^2`, `Sqrt[a_]` against a literal)
— the matcher can't invert those. Bind linearly + Condition + reconstruct on the RHS. And
verify rules fire through their ACTUAL dispatch path (`Method -> "CRCTable"` /
`IntegrateTable[...]` directly), not just via top-level `Integrate`, which can mask a dead
rule by solving it another way.

## Squared/cubed pattern constants never match numeric args — sweep the whole table (2026-07-11)
After fixing the inverse-trig/hyperbolic `a_^2 x^2` rules, the user pointed at Formula 488
(`Log[x_^2 + a_^2]`) and said "there are still many cases that will fail for the same reason
... We need to fix every rule in the table that has this issue!" Root cause (general): ANY
IntegrateTable pattern that reuses a constant under a power — `a_^2`, `b_^2`, `c_^3`, `c_^4`
— cannot bind against a numeric argument (the matcher does not invert the power), so the rule
silently never fires for concrete input; it only ever matched symbolic squares. ~169 rule
heads were affected across every family. Fix recipe: bind the constant linearly (`a_^2 -> a_`),
recover the linear part via `Sqrt[a]` on the RHS (even powers halve: a^2->a, a^4->a^2, a^6->a^3;
Abs[a]->Sqrt[a]). Signs: `x_^2 - a_` will NOT bind a_ to a negative literal (verified in Sqrt,
1/(...), (...)^(3/2), Log, and trig contexts), so match BOTH signs with `x_^2 + a_` — even-RHS
pairs merge into one unguarded rule (negative a reproduces the minus form); odd-RHS pairs split
on `Not[TrueQ[a<0]]`/`TrueQ[a<0]` with Sqrt[-a]. `Not[TrueQ[a<0]]` fires for positive-numeric
AND symbolic a but excludes negative, preventing the greedy plus rule from shadowing the minus
sibling. Many squared-constant rules turned out REDUNDANT with linear `a_. + b_. x_^n_` forms
that already fire (c^2 block 43-51, 62, 66, single-power c^3/c^4, 356) — delete those rather than
convert. Two pre-existing CRC transcription bugs (Formulas 181, 216) surfaced only once the rules
began firing — re-derive, don't faithfully copy the bug. Separate pre-existing issues NOT in
scope: `1/(...)^n_` reductions (pattern exponent: `Power[Power[E,n],-1]` != `Power[E,-k]`; explicit
`^2` works) and `1/(x^m Sqrt[...])` form-matching. Verify every rule fires through its real
dispatch (`Method -> "CRCTable"`), not top-level `Integrate` which can mask a dead rule by solving
it another way. General lesson: when a table rule "doesn't fire," first check for a bound variable
reused under a nonlinear op.

## Bronstein Risch canonical rep (P0) — 2026-07-12

Building `SplitFactor`/`SplitSquarefreeFactor` (risch_field.c / risch_canonical.c):

- **`Together` does not expand its numerator.** A difference that is algebraically 0
  can come back as an unexpanded, canceling sum. For zero-tests use
  `Expand[Together[a - b]]`, not `Together[a - b]`. (First SplitFactor test "failed"
  on a result that was actually correct.)
- **Field gcd in `k[t]` must special-case a zero operand.** `PolynomialGCD[p, 0]` does
  NOT reliably return `p` here; `gcd(c, 0)` came back as `1`, which made Yun's loop
  never reduce `deg(c)` → infinite loop → `out[]` buffer overflow → heap corruption
  (SIGABRT "free list damaged", detected asynchronously so the backtrace was useless).
  Handle `gcd(a,0)=a`, `gcd(0,b)=b` explicitly (degree `-1` marks the zero poly).
- **Splitting-factorization output is only unique up to units of the field `k=C(x)`.**
  A monic-in-`t` gcd makes the factors monic (`t-1`, not Bronstein's `4x^2(t-1)`), and
  the product of monic factors reconstructs `monic(p)`, not `p` (differ by `lc_t(p)`).
  Test via reconstruction × content and normal/special classification, or pin the
  canonical (monic) special part; don't string-match Bronstein's content-carrying forms.
- **`expr_copy` is a refcount bump, not a deep copy** (`e->refcount++`); `expr_new_function`
  copies the args *array* and *adopts* the element references. So `free(arr)` after
  building a function node is correct and must NOT be paired with freeing the elements.
- New `src/calculus/*.c` is auto-globbed by the makefile but must be added to
  `tests/CMakeLists.txt` `COMMON_SRC` (and the test target added) or the test won't link.

## P1 Phase C — structure-oracle tower replacement is net-negative (2026-07-14)

**Pattern:** Before a "full replacement" of a working heuristic, PROBE whether the
gap it targets is real in the live system. The gaps doc flagged G-A2 (dependent
logs inflate the tower), but the live Risch tower engine already tolerates
dependent generators (each becomes its own tower variable with a valid triangular
derivation, gated by diff-back). A blanket structure-oracle log collapse
REGRESSED the Bronstein `Log[x/Log[x]]` example — a composite log inside a
`1/Log[...]^2` denominator became a coupled two-log denominator the integrator
declines.

**Rule for myself:** (1) A "replacement" that rewrites integrand kernels can turn a
clean single kernel into a harder coupled form — collapsing is only safe for
redundant EXTRA generators, never for kernels appearing in denominators.
(2) Capture a regression baseline (anchor integrals + suite pass/fail) BEFORE
touching a core subsystem, and revert immediately on the first regression rather
than patching around it. (3) Decision routines (LogReducible / ExpReducible /
LogarithmicDerivativeOfRadical) are valuable as reusable builtins even when the
wholesale live-oracle swap is not worthwhile.

## 2026-07-14 — Don't patch Risch deficiencies with Weierstrass
Directive (user): rational trigonometric integrals must be integrated by the
GENUINE Risch machinery — the complex-exponential tower (TrigToExp → integrate over
the E^(ix) monomial → ExpToTrig with REAL reconstruction of the log part) and the
real §5.10 hypertangent case — NOT by the Weierstrass t = Tan[x/2] half-angle
substitution and NOT by routing through Jeffrey–Rich. The half-angle form is ugly
(raw Tan[x/2]) and, more importantly, papers over the real deficiency instead of
fixing it.

What went wrong: I added an rt_weierstrass_case (t=Tan[x/2]) dispatch to close
Sec/Csc/1-over-(2+Cos) and then promoted it ahead of Jeffrey–Rich at the top level.
It regressed Sin[x]^2 (clean (2x-Sin[2x])/4 from the genuine exp route → ugly
Tan[x/2] form) and was a patch, not a fix. Reverted the whole thing (branch reset).

Rules for myself:
1. When an integrand class is handled poorly, FIX the genuine algorithm (real
   reconstruction of the complex log part; complete the rational-of-E^(ix) route;
   relax an over-strict §5.10 gate) — do NOT bolt on a substitution that competes
   with the genuine route.
2. Before "improving" trig integration, capture what the GENUINE Risch route
   (Integrate`RischTranscendental) already produces on clean main — much of it is
   already clean (Sin^2, Sin^3, Tan). Only the true gaps (I-laden Csc, declined
   Sec) are the work.
3. Never promote a new stage ahead of an existing one without checking it does not
   intercept cases the existing stage handles more cleanly (Sin^2 regression).
4. REPL JSON output: parse with python (json), not sed — sed mangles Floor[...] and
   `/` in payloads and falsely reads them as empty/declined.

## Simplify I-laden collapse fallback + masked-failure lesson (2026-07-16)

Task: make Simplify prove `x E^x Sin[x]` Risch diff-backs zero. Root cause: the
exact grid zero-test (`trigexp_rational_is_zero`) declines BY DESIGN on bare
polynomial dependence on the kernel var and on mixed real+imaginary exp kernels
(`E^((1+I)x)=E^x·E^(Ix)` read as independent opaques). Fix: `transform_trigexp_vanish`
now, ONLY when that test returns UNKNOWN (never FALSE) and complexity ≤ 512, tries
`TrigToExp[e]`; a literal `0` (via the evaluator's automatic E^a·E^b→E^(a+b) merge,
NO Together/grid) is a proof. Sound, cheap, leak-free.

Rules for myself:
1. When extending a decision-procedure fast path, gate the new fallback on the
   rigorous test DECLINING — never run it when the rigorous test already proved a
   verdict (wastes work) and never unconditionally (here: unconditional TrigToExp
   reintroduces the exp-form blowup the grid test exists to avoid — the UNKNOWN+cap
   gate is load-bearing).
2. MASKED FAILURES: an assert-active test suite ABORTS at the first failure, hiding
   every later test. Fixing an early failure UNMASKS later ones — that later red is
   NOT necessarily your regression. Prove it: reproduce the newly-visible failure on
   a clean worktree of the true committed HEAD (`git worktree add /tmp/x <sha>`).
   Here Csc[x]^3 returned unevaluated on HEAD 0ee179d too → pre-existing + flaky,
   not caused by my change nor the earlier modularization (which the abort had also
   shielded from ever checking test_circular_trig_integration).
3. Pipe vs C-test divergence: a case can decline deterministically in a cold pipe
   but pass in the warm C-test process (memo/symbol state). Don't conclude "broken"
   from the pipe alone.

## A "clean" fast-path answer can hide a divergence that cancelled (2026-07-28)

`Limit[Cos[1/x] - Cos[1/x + 1], x -> 0]` returned `0`. Substituting `x -> 0`
makes both terms `Cos[ComplexInfinity]`; the `Plus` cancels them; the
`is_divergent(result)` guard sees a clean `0` because by then the divergence is
gone. The function oscillates over `[-2 Sin[1/2], 2 Sin[1/2]]`.

Rule: when a fast path justifies itself with "the substituted answer came out
finite", the guard belongs on the **inputs to the fold**, not the output. Plain
substitution is a limit only where `f` is *continuous*, and a divergent inner
argument IS discontinuity. `has_divergent_inner_arg_at` in `src/calculus/limit.c`
walks every argument of every function node that mentions `x`, substitutes it
alone, and refuses if it diverges — on the **`Together`-cancelled** form, not
the original, or a removable singularity like `(x^2-1)/(x-1)` at 1 gets refused
too (the first cut did exactly that, and `limit_tests` caught it). The same failure shape lurks anywhere the
evaluator normalises infinity-valued subterms — a cancelled `Infinity -
Infinity`, `0 * ComplexInfinity`, `1^ComplexInfinity`.

## A flatness invariant an un-re-evaluated builtin result can violate (2026-07-28)

`TrigToExp[x Sin[x]]` returns `Times[c, Times[x, E^(I x)]]` — a nested `Times`,
even after `Expand`. The evaluator flattens `Times` when *it* evaluates, but a
builtin that hands back a freshly built tree can leave the invariant broken.

Rule: any code that walks `Times`/`Plus` factors structurally must recurse
through nested same-head nodes rather than reading `args` once. In
`limit_osc.c` this bit hard and silently: `Sin[x]` classified correctly while
`x Sin[x]` dropped its `E`-factor and mis-classified the whole limit. The
symptom was "works on the simple case, abstains on the case with one more
factor" — which reads like a missing rule, not a collector bug.

## PossibleZeroQ before a structural check turns a decay into a wrong answer (2026-07-28)

`limit_osc.c` pruned zero-amplitude groups from the normal form *before*
checking that every amplitude was oscillation-free. `PossibleZeroQ` samples
numerically, so `(2 Sin[t])^(t^2)` — which underflows wherever `|2 Sin t| < 1`
— read as zero. The only group got dropped, the normal form came out empty,
and `Limit[(2 Sin[1/x])^(1/x^2), x -> 0]` answered a confident `0` for a
function that is unbounded.

Rule: **structural gates run before numeric ones.** A numeric zero test is a
heuristic that can only be trusted on inputs a structural check has already
vouched for. Where the order is forced the other way, ask what a false "zero"
would do — here a false zero on a genuinely *decaying* amplitude is harmless
(it is exactly what the squeeze rule would have done), so only the impure case
needed protecting.

## `make | grep ... | head -N` can SIGPIPE the build and leave a stale link (2026-07-28)

Filtering a build with `make -j8 2>&1 | grep -E "error" | head -3` tears the
pipeline down early and can kill `make` **after** the objects compile but
**before** the link. Twice in one session that left `./Mathilda` carrying an
older `limit.o` with the new layer absent — and because the binary's mtime then
matched the objects', a follow-up `make` printed "Nothing to be done for
`all'" and changed nothing.

Symptom to recognise: a feature that worked five minutes ago behaves as if it
was never written, and re-running `make` prints nothing. The tell is
`ls -la ./Mathilda src/**/changed.o` showing the **binary older than an
object**.

Rule: never pipe `make` into `head`. Redirect to a log
(`make -j8 > /tmp/build.log 2>&1; echo rc=$?`) and grep the file afterwards.

## A soft-assert `FAIL:` prints at the TOP of the log and still exits 0 (2026-07-28)

`test_limit_assumptions.c` had been failing since the previous commit —
`Limit[x^n, n -> Infinity]` was pinned to the old `E^DirectedInfinity[Log[x]]`,
which the `exp_of_limit` fix correctly turned into an honest unevaluated form.
I ran the suite, saw `All limit_assumptions tests passed!` in a `tail -4`, and
committed.

Two traps compounded:

1. The suites are built with `NDEBUG`, so a failed assertion prints
   `FAIL: <input> / Expected: ... / Actual: ...` and **keeps going**. The exit
   code is 0 and the closing "All ... passed!" banner still prints.
2. The failure was in the *first* test, so it scrolled off the top. A `tail` of
   the log is exactly the wrong window.

Rule: judge a suite by `grep -c 'FAIL'` over its **whole** output, never by the
exit code and never by the tail. Run it as
`./t > /tmp/t.log 2>&1; grep -n FAIL /tmp/t.log` and read the count.

Corollary: when a change alters what a limit/integral *returns* in an edge
case, grep the whole test tree for the old printed form
(`grep -rn "E^DirectedInfinity" tests/`) before assuming nothing pinned it.

## When a fix removes a malformed output, grep for who was consuming it (2026-07-28)

Making `exp_of_limit` refuse a residual infinity was correct — `Limit[E^(I x)/x,
x -> Infinity]` had been answering `E^DirectedInfinity[I]` instead of `0`. But
`E^DirectedInfinity[dir]` was not merely noise: the Frullani pre-pass in
`integrate_ramanujan.c` *pattern-matched on it*, resolving `dir < 0` under the
assumptions to get `f(Infinity) = 0`. Deleting the form silently broke
`Integrate[(E^(-a x) - E^(-b x))/x, {x, 0, Infinity}]` on that route.

A malformed intermediate value is load-bearing more often than it looks — it is
the only channel through which the producer's internal knowledge reached the
consumer.

Rule: when a change stops a function returning some distinctive shape, grep the
tree for that shape (`grep -rn "DirectedInfinity" src/`) before concluding the
fix is local. Then give the consumer a *legitimate* way to get what it needs —
here, the limit of the exponent, which is decidable — rather than restoring the
bad output or leaving the consumer broken.

## Two spellings of one integrand is a routing bug, not a coverage gap (2026-07-28)

`Integrate[E^(1/2 Log[Log x] - 1/Log x)/(x Log x^2), x]` closed to
`-Sqrt[Pi] Erf[1/Sqrt[Log x]]` while the *identical* function written
`E^(-1/Log x)/(x Log x^(3/2))` came back unevaluated. It read like a missing
case in the Knowles erf engine. It was not: the engine was never called. A
scope gate four layers up (`rt_has_algebraic_of_x` in
`builtin_rischtranscendental`) saw `Power[Log[x], Rational[-3,2]]`, classified
it as an algebraic extension, and returned NULL before the dispatcher ran.

Rule: when two spellings of the same expression give different answers, the
defect is almost always in **routing**, not in the engine that should have
answered. Find out whether the engine ran at all before reading a line of its
code — a one-line `getenv`-gated `fprintf` at each entry point localises it in
one build, where reading the engine can burn an hour on the wrong file.

Corollary on relaxing a soundness gate: do not widen the predicate. Admit the
narrow case, transform it into the form the working spelling already takes, and
require an independent certificate (here a diff-back against the *original*
integrand) — then withhold anything the relaxed field cannot justify, which for
a Risch path means never emitting the non-elementary certificate from it.

## A wrong number and a slow number are the same defect (2026-07-29)

`N[Sin[3141592653589793238]]` answered `-0.641653` instead of `-0.446315`.
The root cause was one line — machine-mode `N` converted the exact leaf with
`(double)v` before `Sin` ever saw it — but the sweep written to *test* the fix
found four more defects in the same family, three of which nothing else would
have caught:

- `N[Exp[1000]]` was `inf.0` (machine numbers have a 53-bit mantissa but an
  arbitrary exponent; the codebase already knew this for `N[1001!]`);
- `N[Gamma[2^53+1]]` **aborted the process** inside GMP;
- `ArcSec`/`ArcCsc`/`ArcCoth` took the wrong branch at machine precision;
- `Sqrt[3141592653589793238]` took **24 seconds** (trial division to
  `sqrt(n)`), which the sweep surfaced only as a timeout.

Rules this session earned:

1. **Report an unexplained slowdown as a defect, not as a test-tuning
   problem.** The first move on `Sqrt@pi-digits` timing out was to exclude it
   from the suite so the suite stayed under its alarm. That is backwards: 24 s
   for something `FactorInteger` does in 3.6 ms is the bug. Excluding it hid a
   ~3400x regression that a one-line trial-division bound fixed. If a case has
   to be excluded to keep a suite fast, first prove the case *deserves* to be
   slow.

2. **Give a stress harness a per-case timeout and a fork, from the start.** A
   suite whose whole job is hostile inputs will meet a hang (`N[Erfi[2^53], 30]`
   never terminates) and a crash. Run each case in a forked child with its own
   alarm so both become *recorded outcomes*; a bare `alarm()` in the parent
   kills the run and tells you nothing about which case did it. A one-line
   `current_case` buffer printed from the SIGALRM handler localised the hang in
   a single run.

3. **`expr_to_mpz` initialises its target.** `mpq_init(q)` followed by
   `expr_to_mpz(x, mpq_numref(q))` allocates limbs and immediately leaks them.
   Valgrind only names this if you compare against a *baseline run of the same
   binary* — the macOS startup noise (~13,376 bytes / 418 blocks) is large
   enough to swallow it otherwise. Always diff the leak summary of the workload
   against the leak summary of `1+1`.

4. **The invariant `N[f[x]] == N[f[x], 30]` is worth more than a reference
   table.** It needs no oracle, it applies to every numeric builtin uniformly,
   and it is precisely what the bug violated. Pair it with a gap file that fails
   on both an *unlisted* gap and a *stale* one, so the list can neither grow nor
   rot silently.

## Compiled functional programming (2026-07-29)

- **A compiled fast path must never answer where the interpreter declines.**
  Four heads needed a runtime guard for exactly this: `Fold` over `{}`,
  `Nest`/`FixedPoint` with a negative count, and any unbounded iteration at the
  10^6 cap. In each the interpreter leaves the whole expression unevaluated,
  where a counted loop would silently return the seed. Before compiling a head,
  read its interpreter implementation for the cases that return `NULL`.

- **A branch guard's test must be the FAILING condition, not the good one.**
  `JZ` skips the following instruction when the test is false, so
  `GE_I rc, n, 0; JZ rc -> skip; FAIL` fails on the *good* path. Both guards
  shipped inverted and the disassembler showed it in one line — `CompilePrint`
  before theorising about a wrong answer.

- **Check that a failure signal is actually consumed.** `compiled_eval_real`
  computed `failed` and never read it. Harmless for as long as no opcode an
  all-Real program could contain was able to fail; the first such opcode made it
  a wrong answer. When adding a way to fail, grep every entry point for the flag.

- **Compiling a head can require fixing the INTERPRETER first.** `Fold` left an
  `NDArray` unevaluated (an NDArray is atomic, so the element walk missed it),
  so there was nothing to be parity with. Same for `Select`, `Join`, `First`,
  `Differences`, `RotateLeft/Right`, `Riffle`, `Partition`, `TakeWhile`,
  `AllTrue`/`AnyTrue`/`NoneTrue`.

- **Benchmark the compiled array path with a PACKED argument.** Over a plain
  `List` a compiled `Map` measured 1.0x — both sides dominated by packing 200k
  `Expr` nodes at the boundary, and the "interpreted" side already using the
  legacy `numloop` fast path. Packed in and out, the same body is 277x.

- **A test helper's variable name is part of its contract.** `ref_at` binds
  `xq`; eight `Table` parity cases written with `x` all reported "shape/kind
  mismatch" against a reference that was still symbolic.

## NDArray gaps and the selection heads (2026-07-29)

- **An `NDArray` is ATOMIC, so any builtin that walks
  `arg->data.function.args` silently ignores one** and returns the call
  unevaluated — while the identical `List` call works. Seventeen heads were in
  that state (`Select`, `Join`, `First`, `Differences`, `Riffle`, …). The fix
  that generalises is `ndstruct_delist_repack`: materialise, reuse the ordinary
  List implementation, repack. The ANSWER then comes from the List path and is
  identical to it by construction — only the packing is new.

- **A test helper's comparison decides what it can see.** `arr_cmp` reduces both
  sides to `(Re, Im)`, so it reports a Boolean result as a "shape mismatch". Six
  passing behaviours looked like failures until the assertion changed to
  `expr_eq`, which is also stricter — it compares heads and dtypes, so a Real
  answering where an Integer should now fails rather than compares equal.

- **A legitimate decline is not a test failure.** `parity_arr` counts any
  declined trial as a failure; `Select`/`TakeWhile` decline on an empty result by
  design. Give such tests an explicit `may_decline`, or the harness pushes you
  toward making the code answer where it should not.

## Retargeting an engine: measure the premise first (2026-07-29)

- **"The new engine dominates the old one, so delete the old one" is a claim to
  measure, not to assume.** Mine was false: the Compile[] engine beats
  `src/numloop.c` on `Nest` (2.5x) and `While` (1.6x) but LOSES on `Do` (1.2x)
  and on `Map` over a plain List (1.1x) — the latter because it must pack 200k
  `Expr` nodes at the boundary and unpack them again, which numloop skips by
  walking the List. A wholesale retarget would have slowed the two most common
  loop constructs. Benchmark both engines on identical bodies before planning a
  removal.

- **Read the disassembly before blaming dispatch.** The compiled `Do` was losing
  on INSTRUCTION COUNT, not VM speed: four of eight inner-loop instructions were
  pure loop control, and `OP_LOOP` (increment+test+branch in one) already existed
  and was used by the fused array loops but by no counted loop. One `CompilePrint`
  showed it; no amount of theorising would have.

- **A test that pins codegen shape has to move with the codegen.** An assertion
  that `INC_I` appears in a `Do` disassembly failed when the loop started closing
  with `OP_LOOP`. The right fix was to assert the NEW, more specific opcode (and
  to add a non-unit-step case asserting the old one), not to weaken the check.

- **`#ifdef` on a name a header `#define`s as a VALUE is always true.** The
  overflow build switch was first called `COMPILE_WRAP_INT`, which is also the
  public flag *bit* in `compile.h`. `#ifdef COMPILE_WRAP_INT` in the VM was
  therefore true in every build, the checks were compiled out, and every test
  silently exercised the wrap path — the symptom was "my new code is not in the
  binary", which sent me hunting stale objects for a while. Name a build switch
  after the layer it controls (`VM_NO_INT_CHECK`, like `VM_NO_THREADED`) so it
  cannot collide with a flag value.

- **Before delegating a new element type to an existing library function, check
  what it ACCUMULATES IN.** `NDT_INT64` arrays reached `ndred_total_all` and the
  `flatten_into` packer, both of which route every element through a `double`.
  Nothing errored; `Total[{9007199254740993, 1}]` just came back one short. Exact
  paths (`ndt_get_i`/`ndt_set_i`) had to be added at both ends. A lossy
  delegation is worse than a bail, because a bail is visibly slow and this is
  invisibly wrong.

- **A bail test proves nothing unless you know WHICH bail you got.**
  `must_bail_raw("NestList integer body", …, in2, RI2, 1)` passed for years
  because nargs=1 left `n` a free symbol — it was asserting "a free symbol
  bails", not the integer-history rule its comment claimed, and would have kept
  passing whatever happened to that rule. `CompileDiagnostics` reports the actual
  cause; assert on it, and add the opposite-direction test (`must_compile_raw`)
  when a restriction is lifted.

- **Result HEADS need their own sweep; value tests are structurally blind to
  them.** `35` and `35.` compare equal, so no amount of numeric parity testing
  could see that ten integer-closed heads were coming back as Reals. A 20-line
  sweep over every `NumericFunction` head comparing `Head[h[3]]` against
  `Head[Compile[…][3]]` found all of them in one run, and separated the real bugs
  (integer-closed) from the inherent divergences (symbolic, Rational) — which
  hand-enumeration would not have.

- **When a feature flag turns out to buy nothing, say so.** The
  `"CatchMachineIntegerOverflow" -> False` option was asked for partly for speed;
  measured, it is 0% because the design bakes the choice into each instruction so
  the fast path is byte-identical. Reporting it as a semantics switch (and naming
  the build flag that DOES recover the 4%) is more useful than quietly shipping a
  knob that does nothing for the stated reason.

## Automatic packed arrays (2026-07-30)

- **A representation change is invisible to value tests by construction, so
  differential sweeping is the only thing that finds its bugs.** Switching on
  automatic packing exposed six wrong answers, none of which was visible by
  reading the code. All six came from one mechanical technique: evaluate the same
  expression over a packed value and over the identical plain list
  (`MATHILDA_NO_PACK=1`), for every packed-aware head (134 cases) and every
  registered ndarray kernel (166 cases), and diff. Hand-enumeration found none of
  them; the sweep found all of them in two runs. When adding a second
  representation for an existing value, write the sweep before the producers.

- **An invariant enforced by mutation is not safe under a convergence test that
  cannot see the mutation.** The transparency gate materialises a buffer in place
  and reports `*changed`. But `evaluate`'s fixed point is `expr_eq(current,
  next)`, and `expr_eq` is *deliberately* blind to packing — that blindness is
  what makes Association lookups work. So a step whose only effect was
  materialising looked like no progress and was discarded. Cost: a nested `Table`
  came back as a List of packed rows. If a pass's only effect is invisible to the
  comparison that decides whether to keep it, the pass needs its own signal.

- **An implicit opt-in is the opposite of an audited claim.** `packed_aware` was
  meant to mean "I have been checked against a buffer". But the ndarray kernel
  setters set it as a side effect, so ~80 heads claimed it without anyone
  checking, and six of them (`Floor`, `Ceiling`, `Round`, `IntegerPart`, `Sign`,
  `Im`) answer with different element HEADS than the list does. Having a machine
  kernel is a different claim from matching the list's heads; the registration
  conflated them. Needed a `symtab_clear_packed_aware` to undo.

- **A namespace prefix is not a membership test.** The `$AutoCompilation` /
  `$AutoArrayPacking` assignment hook keyed on the `$` sigil for cheapness, then
  built a probe value — evaluating a delayed right-hand side. The REPL hooks
  (`$Pre`, `$PreRead`, `$Post`, `$PrePrint`, `$Epilog`) share that namespace with
  held right-hand sides, so all of them began evaluating at definition time.
  Check the name against the actual set *before* doing anything with a cost or a
  side effect.

- **A performance gate calibrated on ordinary work is a landmine for any change
  that makes ordinary work faster — and it will be in more than one file.**
  Phase 0 moved `bench_eval`'s calibration off `Total[Range[40000]]` precisely
  because packing would make it ~20x faster. `bench_assoc` had the *same*
  divisor, was missed, and failed all nine of its operations at once with nothing
  actually slower. When defusing a calibration landmine, grep for the pattern
  rather than fixing the file that prompted it.

- **A performance win in one direction can be a regression in the other, and only
  measurement tells you which.** Packing exact-integer lists made `Length` 87000x
  faster and `Total[Range[10^6]]` **1.55x slower**, because the safety gate had to
  materialise every integer buffer before any reduction. The int64 exact paths
  were filed as "pure optimisation, not correctness" — switching on the producers
  promoted them to load-bearing. Benchmark the whole surface after a
  representation change, not just the case that motivated it.

## The Compile[] boundary and packed arrays (2026-07-30)

- **When a fast path is mysteriously not firing, check the GATE before the path.**
  A packed argument to a `CompiledFunction` measured 75x slower than the identical
  visible `NDArray` — two values differing in one enum field. The boundary code was
  fine; the transparency gate was materialising the buffer before
  `compiled_function_apply` ever saw it, because a `CompiledFunction`'s head is an
  `EXPR_COMPILED` with no `SymbolDef` and the gate's allowlist is keyed on the
  symbol table. An allowlist cannot see a head that is not a symbol. Diagnosing
  this by reading the boundary code would have taken arbitrarily long; comparing
  two values that differ only in presentation found it in one measurement.

- **"Derived" and "produced" are different rules and must not share code.** A
  derived array inherits its source's presentation with NO size threshold —
  `Sin[packedList]` is packed however short it is. A producer applies the
  threshold. Using the producer opener for a derived result made
  `Map[#^2 &, ToNDArray[{1., 2., 3., 4.}]]` come back unpacked while `Sin` on the
  same value stayed packed. Two openers (`ndbuild_open` vs `ndbuild_open_like`),
  not one with a flag.

- **One boolean answering two questions is a latent bug waiting for a third
  case.** `packed[i]` at the compile boundary meant both "we own this" and "the
  argument was not an NDArray, so unpack the result". That was sound while a
  borrowed `EXPR_NDARRAY` could only be the visible head. Packing added a third
  input kind and a dtype cast that makes a temporary out of a borrowed argument —
  and the two meanings came apart. Split it into ownership + a three-way kind.

- **Fix the wrong answer in the area before you widen its reach.**
  `Compile[{{u, _Integer, 1}}, u * 2][{1, 2, 3}]` gave `{2., 4., 6.}` — an array
  opcode's scalar operand could only be Real or Complex. Pre-existing, nothing to
  do with packing, and reproducible on a three-element plain List. But returning
  int64 buffers from the boundary would have made it far more visible, so it was a
  prerequisite rather than a separate ticket.

- **Measure the workload you made slower, not only the one you made faster.**
  Automatic packing made `Map[#^2 &, x]` at 10^6 **1.9x slower** and
  `Map[Sin[#] Exp[-#] &, x]` **6.2x slower**, because a packed argument bypassed
  numloop's compiled loop (it tested `EXPR_FUNCTION`) and fell to a per-element
  interpreter walk. Every value test passed. The regression was found only by
  timing the head that matters most on both representations — which is now a habit
  worth keeping for any representation change.

## A missing fast-path opt-in has no symptom — only a timing comparison finds it (2026-07-30)

Writing `docs/design/performance.md` (38 HPC kernels vs Mathematica) found more
defects than any code review of the same subsystem had. Every one was *correct*
and *quiet*: right answer, slow path, no failing test.

The packed-array transparency gate's rule is "materialise for any head that has
not opted in". That makes a missing opt-in fail **safe**, which is the right
design — and it also makes it **invisible**. `Nest` was materialising a 512×512
buffer on every iteration (2.19 s where the same `Do` loop took 0.017 s) and
nothing anywhere said so.

Rules for next time:

1. **When a subsystem is gated by an allowlist, the allowlist is a to-do list.**
   Enumerate the heads that dispatch on the fast path (`grep -l` for the guard)
   and diff that against the allowlist. Three of this round's fixes were exactly
   that diff: 26 linear-algebra heads, the `Nest` family, the structural family.
2. **A missing opt-in can be a crash, not just a slowdown**, when the same test
   selects both the fast path and the correct algorithm. `linalg_call_has_ndarray`
   read false after the gate materialised, so a machine-real solve took the exact
   fraction-free path and overflowed the stack.
3. **Ask the diagnostic tool about the bodies you already believe compile.**
   `CompileDiagnostics` reported `"Compiled" -> False` on a Sieve and a Collatz
   search for one missing form (two-argument `If`). It had existed the whole time;
   nobody asked it.
4. **Benchmark against another system, not against yourself.** A self-comparison
   ("packed vs unpacked") cannot show that both arms are 100× off. Every gap above
   was visible only as a ratio against Wolfram.
5. **A benchmark can be wrong the way a program can.** The Lennard-Jones point set
   built from `Mod[a k, m]` cycles, so it repeated *points*; two coincident bodies
   overflowed the 1/r¹² term, the compiled call correctly bailed on the non-finite
   result, and it read as an 89× performance cliff. Put an answer next to every
   timing — the value column is what caught it.
6. **Measure wall clock.** `Timing[]` is CPU time summed over threads and
   over-reports every threaded/BLAS path by ~the core count. `AbsoluteTiming` had
   to be added before any of this could be measured honestly.

## A fast path that bypasses initialisation is worse than a slow one (2026-07-31)

`RandomInteger[{1,10}, 300]` **hung** on `main`, and `RandomInteger[{1,1024}, 300]`
answered 300 copies of `1`. Both needed the same two conditions: `n` past the
packing threshold, and no earlier random call in the process.

The cause was a fast path added for speed that drew from the xoshiro generator
directly, where every per-element helper called `ensure_rand_init()` for itself.
Against an all-zero state — xoshiro's one fixed point — `xs_next()` returns 0
forever: a power-of-two span silently answers the range minimum, and any other
span spins in the rejection loop.

Rules:

1. **When adding a fast path, list what the slow path does per element that the
   fast path now does once — or not at all.** Seeding, validation, precision
   checks, error reporting. Each is a candidate for exactly this bug. The slow
   path here called `ensure_rand_init()` per element; the fast path called it
   never, and that difference is invisible in a diff that only shows the new loop.
2. **Put the invariant where it cannot be bypassed, and measure the cost rather
   than assuming it.** `ensure_rand_init()` now lives inside `xs_next()` itself.
   The branch was already being paid by `RandomReal` per element, which still
   draws at 2.3 ns — so the argument against it was never true.
3. **Do not make a loud failure quiet in the name of robustness.** The first fix
   also gave the generator state a plausible nonzero default. That removed the
   hang, and it removed the *regression test's ability to fail* — an unseeded
   generator would then produce a valid but identical stream on every run, which
   is a far worse bug than a hang. Reverted: the state is deliberately left zero.
4. **A regression test for a fresh-process bug must run first.** In
   `test_random.c` any earlier test seeds the generator and makes the check
   vacuous. Its position in `main()` *is* the test, and it says so in a comment.
   Verified by removing the fix and confirming it hangs.

## Per-call costs that scale with the data are invisible until you vary the data (2026-07-31)

`Interpolation` evaluation cost time proportional to the size of its own table —
151 µs per point at 10⁴ nodes, 906 µs at 5×10⁴ — so resampling was quadratic and
a 10⁵-node table could not be benchmarked at all (228 s). Four separate causes,
and the interesting part is that a previous round had already found and fixed a
*fifth* one, leaving a comment about it in the file.

Rules:

1. **Hold each input dimension fixed in turn.** One timing tells you nothing.
   Table size fixed / points varied, then points fixed / table varied, separated
   "cost per point" from "cost per call" in two measurements and pointed straight
   at the remaining O(n²) in the grid build.
2. **Profile before the second fix.** The first fix (memoising the value tensor)
   won 27× and the row still looked quadratic; guessing again would have been
   cheap and wrong. `sample` named `interp_apply` and `common_scan_inexact`
   directly.
3. **A memo keyed on `Expr` identity is sound here and O(1) where `expr_eq` is
   O(n)**, because `expr_copy` is a refcount bump — the cache holds a reference,
   so the address cannot be recycled underneath it. The grid cache was already
   testing its own hit with a full structural compare of the table, which cost as
   much per point as it saved.
4. **An insertion sort over already-sorted input is the worst case, not the
   best.** `grid_insert` scanned from the front, and every table built by
   `Table[{x, f[x]}, {x, a, b, dx}]` arrives ascending.

## A representation decision made about one value is paid for by another (2026-07-31)

The third HPC sweep produced seven fixes and six were the same defect: an
operation had a working buffer path and a working List path, and quietly took the
second whenever the two representations met. `PACK_MIN_ELEMENTS` is 250 — a
32-element vector is *correctly* left unpacked — but `X . w` for a 20000×40 `X`
then ran the symbolic loop, 320 ms against 0.31 ms.

Rules:

1. **At a binary operation, pack the small operand up; never materialise the
   large one down.** The threshold judges a value in isolation. A binary
   operation's cost is set by its largest operand, so the isolated judgement is
   the wrong one. Packing is value-preserving by contract, so there is nothing to
   weigh: converting 40 doubles to save 800,000 symbolic multiplies is free.
2. **A fast path that is not opted in does not exist.** Twice in one day I wrote
   a correct fast path, verified it against the List path, and measured no
   change — once because the head was not in `pack.c`'s `AWARE` list so the gate
   had already materialised the arguments, once because the operand needing
   conversion was below the threshold so the function returned NULL before
   reaching the new code. Both times the *values* were right, which is what made
   it silent. **Measure the thing you just changed before believing you changed
   it**, and if the timing does not move, the code is not running.
3. **Check the OUTPUT of a hot function, not just its input.** The single largest
   win was a return statement: a step function took 42 ms on a packed argument
   and 5.75 s on its own output, because building `{a, b, c}` out of packed rows
   materialised every one. The cost appeared in the *next* iteration, so
   profiling the slow call pointed at `Outer` and the arithmetic — all of which
   were innocent and had already been fixed.
4. **Probe the other system before writing a cross-system benchmark.** Two of my
   eight kernels were wrong on the first draft because I assumed
   `matrix - vector` broadcasts. It does not, in either language — `Plus` is
   Listable and threads the *outer* level. One `wolframscript` probe would have
   cost a minute; the wrong assumption cost two rewrites.
5. **A test asserting a fallback is not asserting an invariant.** The `Total[m,
   {k}]` test read `... == Total[list, {k}]` and passed because the spec fell
   through to the List path. When the spec grew a real implementation the test
   failed — correctly — and the right response was to rewrite it to compare
   values across every level range, not to restore the fallback. Comments that
   describe *why the slow path is taken* rot the moment it stops being taken;
   two `packed-arrays.md` claims and two tests had to be rewritten for the same
   reason, and the tests still passed because they used sizes below the
   threshold.
6. **A third measurement separates "slower than a competitor" from "slower than
   the machine".** Adding NumPy — which links the same Accelerate BLAS — moved
   three rows from acceptable to obviously wrong. The sieve is 1.20× *ahead* of
   Mathematica and 26.9× behind NumPy; nothing in a two-system comparison could
   have said so.

## Fourth HPC sweep (2026-07-31)

- **A passing test can be describing the wrong behaviour.** Three ways it
  happened in this codebase, all of which passed for months:
  (a) the assertion compared numeric *distance* where the defect was in element
  *heads* (`Clip` returning `{-1., 0., 1.}` for the List path's `{-1, 0., 1}`);
  (b) the assertion described a *fallback* as though it were an invariant
  (`Total[m, {k}]` "degrades to the List path"); (c) the test data was **below
  `PACK_MIN_ELEMENTS`**, so the path under test never ran. Before trusting a
  test that guards a fast path, check that the path actually executes and that
  the comparison is sensitive to the thing that can break.

- **Compare two spellings of the same operation, not just one against a
  reference.** `FoldList[Plus, 0., NDArray[…]]` and
  `FoldList[Function[{p,q}, p+q], 0., NDArray[…]]` are the same computation;
  after a change they returned different *heads*. No single-path test sees that.

- **An O(1) operation that costs O(n) will not look wrong in a profile** — it
  looks like the function you called. `First[v]` at 123 ms on 10⁶ elements only
  became visible next to `Drop[v, 250]` at 0.88 ms on the same data. When
  probing, always include an operation that *should* cost the same, as a control.

- **An integer division in an inner loop can hide a vectorisable loop behind
  it.** The convolution's affine-stride fast path measured *worse* than the step
  before it, because `(o / stride) % dim` per output was swamping everything. The
  strides are runtime values, so the compiler cannot strength-reduce them; use
  an odometer.

- **A dtype choke point is the right default and the wrong inner loop.**
  `ndt_get`/`ndt_set` is the one place that knows every dtype, which is why it
  should be the fallback — and it is two indirect calls per element where a
  float64 arm is one instruction. `Accumulate` and `Differences` were 4× and 16×
  off NumPy for this reason alone.

- **A loop whose trip count is a runtime 1 still pays a full loop.**
  `Accumulate`'s rank-1 case ran the generic `T`-inner loop with `T == 1`: the
  prologue, the index multiplies and the trip test, all around a single add.
  Specialising it was 3×.

- **Measure the benchmark harness, not just the benchmark.** One row (Jacobi)
  read 223 ms in a full run and 128 ms alone. Bisecting the *prefix* found the
  cause — a preceding `dgemm` leaves Accelerate's threads competing with ours,
  reproducibly, at 1.45×. That is a real finding about the system, and it would
  have been written off as noise.

## Round 8 — two representations, opposite gates (2026-08-01)

- **A safety guard on one representation can be the reason another is
  unguarded.** The packing transparency gate materialises an `int64` buffer for
  any head that has not claimed exactness on one, which is why `Sin` of a
  *packed* integer list has always been right. A **visible** `NDArray` is
  deliberately not gated — naming the head is the request for the buffer — and
  nothing else stood between an integer buffer and a `double` kernel. So every
  `real_closed` kernel truncated: `Sin[NDArray[{1,2,3}, DataType -> "int64"]]`
  was `{0, 0, 0}` and `Exp` was `{2, 7, 20}`. When a guard exists, ask which
  paths *bypass* it, not just whether it works.

- **Timing one operation at a time attributes the cost to the consumer and
  never names the producer.** `Union` at 807 ms, `Tally` at 68 ms and
  `DeleteDuplicates` at 67 ms were all one defect: `Mod` dropped the buffer, so
  they were handed 10⁶ boxed Integers. All three were already on `AWARE` *and*
  `INT64_OK` and were fast the moment the data arrived packed. Packing is a
  chain — audit whether a head **returns** a packed array (`--survival`), not
  only whether it consumes one quickly.

- **`ToNDArray` does not make an `NDArray`.** It returns a *packed List*
  (`Head` is `List`); `NDArray[...]` is the visible constructor. Building the
  audit's third surface out of `ToNDArray` would have made it a force-repack of
  the second and left the surface with no gate in front of it untested — the
  surface where the wrong answers were. Check what a constructor actually
  returns before making it the basis of a comparison.

- **A checksum can disagree with itself across representations.** The sweep's
  `ck` is `Total[Flatten[{x}]]`, and `Flatten` descends only into `List` heads —
  so on a visible `NDArray` it does not reduce, `Total` stays unevaluated, and
  *every correct row* read as a value mismatch. Before believing a wall of
  DISAGREE rows, verify the comparison on a case known to be right.

- **A test that pins the buffer path to the buffer path proves nothing.**
  `test_ndarray_functions.c` asserted
  `Quotient[NDArray[{1.,2.,3.,4.,5.}], 3] == NDArray[{0.0, 0.0, 1.0, 1.0, 1.0}]`
  — Reals. The List path has always given the exact `{0, 0, 1, 1, 1}`, and so
  does Mathematica. The assertion enshrined the defect it was meant to guard,
  because it was written against the implementation rather than against the
  other path. Assert buffer output equals **List** output.

- **`is_packed_list` where `is_ndarray` was meant is a silent 100× cliff.**
  `setop_i64` tested the packed form only, so the whole rank-1 int64 set-op path
  was unreachable from a visible `NDArray` (`Union` 850 ms against 5.85 ms). The
  two predicates read almost identically and mean quite different things; a
  *dispatch* gate almost always wants `is_ndarray`, and only a *presentation*
  decision wants `is_packed_list`.

- **The same asymmetry surfaced three times, in three unrelated subsystems.**
  The kernel engine truncated a visible int64 array; `setop_i64` could not see
  one; and `MemberQ`/`Count`/`Position`/`Cases`/`FreeQ` searched one for
  elements it does not expose and answered `False`/`0`/`{}` — a *confident wrong
  answer*. In all three the packed form was fine, because the transparency gate
  had already materialised it. **Nothing in `patterns.c` mentions arrays at
  all**, so no amount of reading dispatch sites could have found the third. When
  a guard protects one representation, enumerate what reaches the code *without*
  passing through it.

- **"Answered nowhere" is not "answered differently."** The audit's first
  classifier reported 29 rows as `DISAGREE` that were simply undefined
  functions, because `numeric_sweep.agree()` returns False for `"UNEVAL"`
  against itself — correct by its own contract, wrong as a building block. A
  wall of red findings is itself a signal to re-check the classifier before
  chasing any of them.

- **A tool that over-reports is worth fixing before its output is acted on.**
  The survival check flagged `Extract` (3 elements), `TakeLargest` (10) and
  `Cross` (3) as producers that "dropped packing" — but `ToNDArray` deliberately
  ignores `PACK_MIN_ELEMENTS`, so a short result reads as packable when not
  packing it is correct. Six of 44 findings were noise until the threshold was
  applied.

## Ninth round — buffer paths for the 26 heads that declined a visible NDArray (2026-08-02)

- **"Make it evaluate" is not "make it fast", and an audit row cannot tell them
  apart.** The plan inherited from the eighth round was a post-gate in `eval.c`
  that materialises a visible array when a node comes to rest. It would have
  cleared all 26 `ND-UNSUPPORTED` rows and left every one of them materialising
  10⁶ `Expr` nodes — the audit would have gone green while nothing got faster.
  The user's correction ("the fix should be highly efficient, fast paths for
  NDArray objects") is the general rule: **when a metric can be satisfied by
  making the symptom disappear, satisfying it is not evidence the cause is
  gone.** `check_packed_aware.py` and `numeric_coverage.py` are already
  documented as failing this way — registration is not speed — and a post-gate
  is the same mistake with evaluation in place of registration.

- **Count the heads that share a missing capability before writing head-level
  code.** `ArcTan[a, b]` and `Beta[p, q]` looked like two separate gaps. Both
  were `ndarray_map_binary` requiring exactly ONE array operand, and so were
  thirteen other registered-but-unreachable kernels. One function
  (`ndarray_map_binary2`) fixed fifteen heads. The tell was that the kernels
  were already *registered*: a registered kernel that never fires is an engine
  question, not a head question.

- **Marking a head `AWARE` changes what reaches its SLOW path too.** The gate
  stops materialising, so a buffer now arrives at code that tests
  `type == EXPR_FUNCTION` and falls out unevaluated. `Inner` did exactly that
  for any operator pair but `Times`/`Plus`; `Prime`, `PowerMod`,
  `IntegerDigits` and `HypergeometricPFQ` each needed an explicit
  `ndarray_delist_and_reeval` degrade. **Adding a head to `AWARE` is a promise
  about every input it can receive, not only the ones the new fast path
  handles.**

- **A checksum comparison validates the algorithm; only `===` validates the
  kernel.** `ndk_ArcTan2_c` computed `arg` via `csqrt`/`clog` where the scalar
  builtin calls `atan2`, and had been 1–2 ulp out on 68 of 400 elements since it
  was written. The sweep's tolerance is 1e-5 — correctly, since it compares
  three systems that print differently — so it was never going to report it. A
  kernel and its scalar twin are the *same* system and should be held to
  element-wise identity.

- **A negative performance result is worth recording precisely.** A float64 hot
  lane was added to both binary map chunks by analogy with `ndu_hot_chunk`,
  which is most of the unary elementary set's win. Measured: **8% on `ArcTan`,
  nothing on `Beta`.** Two-argument kernels are libm-bound, not marshalling-
  bound. Writing "8% and nothing" into the comment stops the next round
  re-deriving the same disappointment.

- **Checking whether a finding is *right* is worth as much as fixing it.** The
  eighth round listed the 6×6 `Dot`/`Inverse`/`LinearSolve` rows among the 26.
  Re-probed, all three answered correctly and always had — and running down why
  the row existed found `Flatten` treating a visible `NDArray` inside a `List`
  as an atom, a fourth instance of the same asymmetry in a fourth subsystem. The
  bug was in the *checksum*, which nobody would have audited.

- **The RNG is part of the answer.** `RandomSample`/`RandomChoice` gather from
  the buffer through the *same* `fisher_yates_sample` / `random_index` calls the
  List path makes, not a new shuffle. A separate implementation would have made
  `SeedRandom[1]; RandomSample[v]` depend on whether `v` happened to be packed —
  a surface disagreement with no error message and no way to see it coming.

- **`chk_eq` compares against a literal string, not an evaluated expression.**
  Half the first draft of the new tests asserted `f[NDArray[...]]` against
  `"f[{...}]"` and compared an `NDArray[...]` printout to that text. Use
  `Normal[lhs] === rhs` → `"True"`, and remember the printer writes `2.0`, not
  `2.`.

- **A control row is what turns a measurement into a diagnosis.** `GCD` and
  `LCM` measured 2.6×/3.8× slower packed than visible and could have been
  written down as "packed set-op weirdness". Timing `Mod` and `Quotient`
  alongside them — same kernel machinery, same shape, **not** `Orderless` —
  gave 2.19 ms on both surfaces and named the cause in one step:
  `expr_compare` materialises a packed list to compare it against a scalar, and
  `Orderless` is what makes that comparison happen. Pick the control by the
  attribute you suspect, not by size.

- **A timed expression that constructs its own operands measures the
  constructor.** The first measurement pass here built the second `NDArray`
  operand *inside* the timed call for `ArcTan[v, w]` and `Beta[p, p]`:
  `t["ArcTan visible", ArcTan[vn, NDArray[Reverse[v], …]]]`. A ~90 ms
  conversion in front of a ~2.5 ms kernel does not add noise, it **is** the
  measurement. Reported 3.6× and 2.7× where the truth is 112× and 222×.
  Worse than the wrong numbers was the wrong *conclusion* they supported —
  "these two are libm-bound, marshalling is not the cost" — which then made a
  float64 hot lane look worthless (8% and nothing) when a real A/B gives 23%
  and 6%. **Hoist every conversion into a preamble**, which is exactly what
  `nd_surface_audit.py` does and why its numbers disagreed with mine by two
  orders of magnitude.

- **When your harness and the project's tool disagree, the tool is right until
  proven otherwise.** The disagreement was visible for hours in
  `AbsoluteTiming` numbers I had already written into three documents. Treating
  a 30× discrepancy as "different data sizes" instead of stopping to reconcile
  it is how a wrong number reaches a changelog.

- **Prefer the existing tool's output to a hand-rolled table.** The audit
  computes plain/packed/visible, gain and skew per probe with its arrays built
  in a preamble. Every hand-rolled table is a second harness that has to be got
  right again, and this one was not.

- **A safety margin is a claim about a trade, and a trade has two measurable
  sides.** `PACK_MIN_ELEMENTS = 250` carried its own reasoning in a comment —
  chosen for "blast radius, not cost", with break-even already known to be
  around n = 2. The reasoning was sound and the constant still cost **544×** on
  `Det` of a 6×6, because neither side had been measured: not what the margin
  bought (swept: no regression anywhere down to 4) nor what it cost (a complete
  LAPACK path unreachable). When a constant is defended by an argument rather
  than a number, that is the constant to sweep.

- **The fast path for "this comparison cannot depend on the contents" should
  still call the real comparison.** Fixing `expr_compare`'s packed-vs-scalar
  materialise, the short version was `return 1`. The version that shipped builds
  an empty `List` stand-in and calls `expr_compare` on it — same tier, same
  answer, but the ordering rule stays in exactly one place. A hardcoded verdict
  in a fast path is a second copy of a rule that something else owns.

- **Lowering a threshold does not add behaviour, it makes existing behaviour
  reachable — including the parts nobody looked at.** `PACK_MIN_ELEMENTS`
  250 → 4 put a 2×2 on the LAPACK path, and LAPACK's `-0.0` for a
  subtraction-reached zero had been there all along at ≥250 elements. Nobody
  had seen it because a matrix small enough to read had never been packed. The
  changed sizes are exactly the sizes a human inspects, so a latent cosmetic
  wart became a visible one. **Before changing a size gate, ask what code the
  new sizes will now reach, not just what the new sizes will cost.**

- **Five test failures from a threshold change were all test-side assumptions,
  and that was still the useful signal.** Every one asserted
  `type == EXPR_FUNCTION` on a result that had merely started packing — no value
  changed. But it is exactly the "blast radius" the old constant was defending:
  code that assumes a numeric List is an `EXPR_FUNCTION`. Product code is
  protected by the transparency gate; C tests bypass it. Hence `test_delist()`
  in `test_utils.h`, and `pack_set_min_elements()` in the one test whose subject
  IS the threshold — a test about what happens below a boundary must name the
  boundary rather than inherit it.

- **A timing tool sharing a machine with anything else is measuring the other
  thing too.** The final audit ran in the same job as a
  `check-array-exactness` pass and reported four `ND-SLOW` rows. The tell was
  internal inconsistency: `nonnegative` tripped at 0.59× while `positive` and
  `negative` — the same operation on the same data — sat at 0.74/0.73. Idle,
  `nonnegative` costs 24.6 ms against the 65–110 ms the audit recorded, and all
  four probes are level. Same lesson as the hand-rolled harness earlier in the
  round, one level up: **check a surprising row against a control that should
  behave identically before writing it down.**

## 2026-08-02 — the sixth sweep: auditing the Compile surface, and a tool that names nobody

- **An audit that reads a curated list can only find what someone already
  thought of.** Four tools guarded the packed surface and all four were green
  on the day `Commonest` cost 880 ms where `Tally` of the identical buffer cost
  21.5 ms. Two read the *source* (so a head with no dispatch is invisible), one
  read *element heads* (Commonest's were right), and one *measured* but from a
  hand-written probe list with no `commonest` entry. The fix is not a better
  list — it is a tool that enumerates the whole symbol table and **discovers
  each head's call shapes by trial**, so nothing depends on remembering a name.

- **One signal is never enough to separate "slow" from "not on the buffer".**
  Cost per element cannot tell a missing fast path from an expensive function;
  the packed/unpacked ratio cannot tell one from a head that never touches
  elements. Both together are decisive. Design the discriminator before the
  harness — otherwise you get a ranked list you cannot act on.

- **A wrong answer can need the head to be nested before it shows.**
  `Compile[{{v,_Real,1}}, Max[v]]` was *rejected*, so nothing looked wrong;
  `Max[v] + 1.` compiled to `v + 1.` and returned a list where the interpreter
  returns a number. Likewise `Floor[v]` alone was right and `Total[Floor[v]]`
  returned `2.96439*10^-323`. **Probing a head in isolation is not probing the
  head.** Every new coverage probe should have a nested form beside the bare
  one.

- **A declared type is a promise to the CONSUMER, not a description.** The
  narrowing kernels declared Real and wrote `NDT_INT64`. Standalone that is
  invisible, because the caller re-reads the buffer's real dtype. Inside one
  program the next opcode reads the slot as declared and gets the integer's
  bits as a double. Wherever two layers each decide a type, one must be derived
  from the other — `nd_unary_elem` now mirrors `ndarray_map_unary` condition
  for condition.

- **A missing arm is not one fact.** `!k->cplx` meant "degrade sentinel" for
  years. It now means three different things (sentinel / narrowing-only /
  integer-only), and a guard keyed on the wrong field re-breaks a class the
  previous fix just closed: keying on `to_int_r` instead of `to_int` left
  `MoebiusMu` uncompilable *after* the narrowing case was fixed. When a
  sentinel gains meanings, grep every test of it, not just the one you came for.

- **A gate that fails from the day it lands is not a gate.** 52 heads are
  legitimately still unlowered. Shipping `check-compile-coverage` as
  "non-empty ⇒ fail" would have made it noise within a week. It ratchets
  against a checked-in `BASELINE` instead: a NEW gap fails, the backlog is
  reported, and a head that starts compiling is named so the line gets deleted.

- **The sweep's own hazards were the expensive part.** `PadLeft[vi, wi]` reads
  its second argument as a dimension spec — two 200000-element integer vectors
  ask for `prod(wi)` elements — and hung the first full run for half an hour
  behind 90-second single-probe retries. Enumerating dangerous heads by name
  missed `ParametricPlot3D`; matching by suffix does not. **For an exhaustive
  prober, the skip table and the timeout budget are the design, not the
  boilerplate.**

## 2026-08-02 (later) — what the sweep's own bugs taught

- **A `Listable` head accepts everything, so "the head changed" is not a test.**
  The first gate run reported half the symbol table, because `BesselJ[v]`
  threads into a List of 50000 *unevaluated* `BesselJ` calls and the result's
  head is `List`. The test has to be `FreeQ[result, H]` — the head must not
  appear anywhere in the answer. Before trusting a probe's notion of "this
  worked", ask what the answer looks like when it *didn't*.

- **`symtab_add_builtin` is not the symbol table.** 313 live names have no C
  registration — everything in `src/internal/*.m`, plus options and colours. A
  source scan cannot even name them. Ask the binary (`Names["*"]`); the
  discovery step drops the ones that are not functions for free, which is
  cheaper than a hand-maintained exclusion list and cannot go stale.

- **A per-process counter needs a per-process question.** The gate diagnostic
  totals by head over the whole run, so gating every shape at once mixed the
  accepted calls with the unevaluated ones and the element count stopped
  belonging to the call being reported. Discover first, then gate only the
  shapes that mean something.

- **A cap that changes the answer is a wrong answer, not a limit.**
  `Length[Range[2000000]]` was `1000001`, silently. Found by accident while
  sizing a benchmark vector — the only way a silent truncation is ever found is
  downstream of the damage. Two rules follow: put the ceiling on the resource
  that actually runs out (bytes, not elements), and *decline* rather than
  truncate, so the caller has something to test for. Worth grepping for other
  `if (count > CAP) count = CAP;`.

- **Marking a head packed-aware is a commitment to its REWRITE TARGET's shapes
  too.** `Subtract` and `Divide` rewrite to `Plus`/`Times`/`Power`, so making
  them aware would have inherited those heads' handling of a symbolic operand —
  which was to leave `packedList + x` unevaluated. The bug had to be fixed at
  the source rather than propagated to two more heads.

- **A benchmark helper that is not `HoldAll` measures nothing.**
  `best[e_] := ... Do[t = Min[t, First[AbsoluteTiming[r = e]]], {5}]` evaluates
  `e` once on the way in and then times an assignment: every row read 0.001 ms.
  Generate the timing code textually, with a DIFFERENT constant per repetition
  so no cache can answer it.

- **Measure the "before", do not infer it.** The gate diagnostic said `Subtract`
  materialised 200000 elements, and the obvious conclusion — `v - 1.` is slow —
  was wrong: the parser desugars infix `-` to `Plus`, so only the *explicit*
  `Subtract[v, 1.]` was ever slow. A `git stash` of `src/`, a rebuild and one
  measurement is four minutes and turns a plausible number into a real one.

- **A diagnostic can name something you never probed.** The first
  baseline-validation run of `nd_fastpath_sweep.py` died with
  `KeyError: 'List'`: an internal `List[...]` assembling a result materialises
  a buffer too, and `MATHILDA_PACK_DIAG=gate` records it by name like any other
  head — so the verify phase went looking for a probe expression that never
  existed. When you join a diagnostic's output back against your own input,
  the diagnostic's key set is not a subset of yours. Filter, do not index.

- **A zero-test that is sound in one direction is not a pivot test.**
  `is_zero_poly` proves zero by polynomial identity: when it says *zero* it is
  right, when it says *nonzero* it may just have failed. `RowReduce` consumes
  precisely the unreliable answer — it needs "this entry is nonzero, pivot on
  it" — so for a *casus irreducibilis* eigenvalue it row-reduced a singular
  matrix to the **identity** and `Eigenvectors` returned three zero vectors.
  Before wiring a partial decision procedure into a caller, ask which of its
  two answers the caller actually acts on.

- **Prefer removing the need for a hard test to strengthening it.** The
  tempting fix was a stronger algebraic zero test (qqbar) inside `RowReduce` —
  broad blast radius, and slow. The adjugate identity
  `M · adj(M) = det(M) · I ≡ 0 (mod q)` yields the same eigenvector out of
  cofactor determinants: no division, no pivoting, so nothing has to be decided
  zero *while it is computed*. The one test left runs after reduction mod the
  minimal polynomial, on a univariate polynomial over `Q`, where the same
  `is_zero_poly` is exact and complete. Move the test to where it is decidable.

- **A test the defining identity cannot fail is not a test.** `m.v == λv` holds
  trivially for `v = 0`, which was exactly the bug — so the regression test has
  to assert *nonzero* first. Same shape as the SVD lesson that reconstruction
  cannot see a wrong basis for a zero singular value: when the wrong answer is a
  zero, every identity that multiplies by it passes.

- **Check the make target exists before believing "tests pass".**
  `make -j8 test_eigen` in `tests/build` prints `No rule to make target` — which
  contains neither "error" nor "Error", so a `grep -E "error|Error"` filter
  reports a clean build and the stale binaries from the last session run
  happily and pass. The targets are `eigen_tests`, not `test_eigen`. Grep the
  build for `No rule` too, or confirm the new test's name appears in the run.

- **A constant that routes around a blow-up is a symptom, not the bug.** Issue
  #41: `Limit[c ArcTan[Sqrt[-1+x]/Sqrt[2]], x->Infinity]` hung while the bare
  `ArcTan[...]` worked. Tempting fix: pull the constant out of the limit. But
  the bare form only worked because `compose_at_infinity` caught it *before* the
  Series layer; `Series[ArcTan[Sqrt[-1+x]/Sqrt[2]], {x,oo,2}]` hangs on its own,
  no constant. The constant merely denied the fast path. Always test whether the
  "working" sibling works for the right reason before declaring the difference
  the cause. The real bug was general (all bounded kernels over shifted radicals
  at infinity) and lived in the shared series machinery, not the Limit layer.

- **Horner series composition nests radical coefficients because Times does not
  distribute over Plus.** `so_compose_scalar_kernel` builds `Σ aₖ uᵏ` by
  repeated `result = result*u + aₖ`; each step's coefficient becomes
  `scalar + u_coef*(prev)`, and `simp`/evaluate leaves `Sqrt[2]*(a + b Sqrt[2])`
  un-multiplied, so depth-N composition nests exponentially. `Expand` performs
  exactly the missing distribution + like-radical collection
  (`Sqrt[2]*(a+b Sqrt[2]) -> a Sqrt[2] + 2b`). Fix: normalize radical-bearing
  coefficients between Horner steps. General across every at-zero kernel.

- **Extracting a square factor from `c^2 * r` must not trial-divide `c`.** The
  squarefree part is invariant under multiplication by a perfect square, so
  `squarefree(c^2 * r) == squarefree(r)`: factor only the small radicand, fold
  `c` into the extracted root, and recover the coefficient<->radicand
  cross-cancellation with gcds. Folding `c^2` in and re-factoring is O(c) and
  hangs on large series coefficients. Prove equivalence to the old form
  exhaustively (a Python model over millions of small inputs) before porting.

- **A node-cached memoization index survives only if the node is stable, and the
  eval clock decides that.** Caching a key→position index on an Association node
  (in `EXPR_FUNCTION` union slack, so `sizeof(Expr)` is unchanged) makes the
  lookup PRIMITIVE O(1), but the interpreter re-*builds* function nodes from
  evaluated args every `evaluate_step` (`eval.c:1197`), so an eagerly-attached
  index lands on the node the fixed-point logic then DISCARDS (it keeps the
  original `current`, frees the structurally-equal rebuilt `next`). Two things
  fix it: (1) attach the index LAZILY in the reader, on the node that actually
  survives; (2) add an in-loop timestamp short-circuit in `evaluate()` (mirroring
  the entry check at `eval.c:1939`) so a value already stamped under the current
  clock is not re-canonicalised each time it is reached mid-loop. Verify O(1) on
  the PRIMITIVE (direct C calls), never through a loop — see next.

- **`Do`/`Table`/`Fold` bump the global eval clock every iteration; `Map` does
  not.** Iterator binding goes through `symtab_add_own_value` (`iter.c:417,442`),
  a symbol-table mutation that bumps the clock, invalidating ALL `last_evaluated_at`
  memoization each step — so a large loop-invariant value (an association) is
  re-evaluated O(n) per iteration regardless of any node-cached index. `Map` with
  a pure function binds no named symbol, so the clock is stable across its
  elements and the memoization/index holds. Consequence: benchmark an "O(1)
  lookup" claim on the primitive or on `Map`, not on `Do[Lookup[a,k],{...}]`
  (which measures O(n) re-canonicalisation, not the lookup). A `Do`-loop timing
  that looks O(n) after an "O(1)" change is this, not a broken index.

- **Immutable-by-convention is the precondition for any node-attached cache.**
  Before caching anything on a shared expression node, audit that nothing mutates
  it in place after construction (`grep` every `data.function.args[i] =` and
  `expr_unshare` site). Associations passed the audit — every update rebuilds via
  `assoc_from_rules`/`assoc_entry_with_value` — except one latent aliasing bug
  (`part.c` `delete_path` wrote a refcount-shared entry's value in place). The
  cache was safe; the bug was orthogonal but real. `expr_copy` is a refcount
  bump, so a "copy" shares the node and its cache; only a physical copy
  (`expr_unshare`) must null the cache pointer to avoid a double free.

## Verify that your verification tool actually verifies (2026-08-05)

`site/verify_tutorial.py` piped a tutorial's `In[]` lines into `./Mathilda` and
parsed the stdout for `Out[]=` lines. But Mathilda serves a **non-tty stdin over
the NDJSON pipe protocol** (`src/repl.c pipe_mode_loop`), not the interactive
`In[]/Out[]` transcript — so the tool matched **zero** `Out[]` lines,
`zip(pairs, [])` iterated nothing, and it printed `OK` for **every** tutorial,
forever. "Verified against the binary" was aspirational, not enforced.

- **Rule**: a checker that can pass with an empty result set is not a checker.
  Before trusting one, feed it a deliberately-wrong expectation and confirm it
  FAILS. (One `MISMATCH` from the fixed tool is worth more than a hundred green
  runs from the broken one.)
- **How to drive Mathilda headlessly**: send `{"id": k, "expr": "..."}` lines on
  stdin, read `{"id": k, "type": "expr", "payload": ...}` back; the payload is
  the exact `OutputForm` a REPL user sees as `Out[k]=`. Match by id, not by
  position, so a `;`-suppressed line (payload `"Null"`) and raw `Print` /
  `CompilePrint` stdout can't shift the alignment.
- **Tutorial `In[k]:=` expressions must be single-line.** The pipe protocol (and
  the verifier) send one line per expression; a wrapped `Compile[...]` across two
  markdown lines truncates to the first line, and the definition silently never
  binds. Caught only because the fixed verifier flagged `logistic[0.5, 20]`
  coming back unevaluated.

## A packed-int64 buffer materialises for any aware head lacking `packed_int64_ok` (2026-08-05)

`N[Range[10^6]]` unpacked to a list of boxed reals while `N[Range[1., 10^6]]`
stayed packed. Root cause is NOT in `N`: `eval.c`'s transparency gate
materialises an `int64` packed buffer to a nested `List` for any packed-aware
head that has not claimed `packed_int64_ok` (the `Sin[int64]={0,0,0}` guard
class), so `N` received a plain list and `numericalize`'s element rebuild dropped
packing. Real buffers skip the gate branch and pass through untouched — hence the
asymmetry between the same operation on int vs real data. Fix = claim
`packed_int64_ok` (so the buffer reaches the builtin) AND make the builtin
actually handle the buffer (`numericalize_rec`'s `EXPR_NDARRAY` case widens
int64→float64 via `expr_new_ndarray_like`, inheriting presentation). One without
the other is incomplete: the claim alone would hand `N` an int64 array it copies
verbatim (wrong: int, not real); the widening alone is never reached.

## A reported build warning can be the visible tip of a chronically-broken degrade config (2026-08-06)

A handful of `-Wunused-function` warnings in `rat.c`/`rootreduce.c` (plus a
failing Linux CI email) turned out to sit on top of a no-MPFR/no-FLINT config
that had been broken far past the reported symptoms: `groebner.h` +
`nsolve_system.c` included `<mpfr.h>` unguarded (the actual CI compile failure),
`nd_ac_prec_free` was defined inside a file-wide `#ifdef USE_MPFR` yet called
unconditionally (a *link* error), and **17** static functions were dead code in
the degrade config. The CI `build-no-mpfr` job had only ever reached the compile
stage — it aborted early on the mpfr.h include — so its green-until-now history
never covered the link or the tail of the file list. Lessons: (1) when a
degrade-config warning appears, fix the whole *class*, not the two files that
happened to be reported, and add a gate (`-Werror=unused-function`) so it can't
silently return; (2) macOS masks this entire class because `mpfr.h` is on the
include path — reproduce the Linux build locally with a **poison stub `mpfr.h`**
(`#error`) injected via `CC="gcc-NN -I<dir>"` ahead of `-I/usr/local/include`,
and `make -k` to enumerate the whole backlog in one pass rather than iterating
through CI one failure at a time. See [[project_use_mpfr_zero_build]].

## A failing test can be right and a deliberate code change wrong (2026-08-07)

`test_quotient` had failed since 2026-07-27: it expected
`Quotient[17.5 + 6 I, 1 + 2 I] == Complex[6, -6]` but the code returned
`Complex[5, -6]`. The tempting read is "stale test, update the expectation to
match the code" — especially because the code change that broke it (commit
`c0c8dcb`) came with a *detailed justification comment*: complex `Quotient` was
switched from `round` to `floor` to "agree with the real branch", on the premise
that `Quotient` is `Floor[(m-d)/n]` by definition.

The premise was false. That is the definition for **real** arguments only; for
complex arguments `Quotient` is Gaussian-integer division, which rounds each
part of the ratio to the nearest integer. One `wolframscript` batch settled it —
and *every* example the commit cited as support was wrong against Mathematica
(`Quotient[5.5 + 1. I, 3.]` is `2` not `1`, `Quotient[10 + 2 I, 3 + I]` is `3`
not `3 - I`). The test had been correct all along.

Rules: (1) when a test and the code disagree, **the test is a hypothesis about
ground truth, not automatically the stale side** — check the authority (here the
local Mathematica kernel) before deciding which to change; the direction of the
fix is the whole question. (2) A confident justification comment is not
evidence; it is exactly what a `wolframscript` probe is for — the more detailed
the rationale, the more it is worth the one call to check. Same
`/Applications/Mathematica.app/Contents/MacOS/wolframscript` pattern as the
`DiagonalMatrix` lesson above. (3) The Mathematica-faithful "nearest" is
round-half-to-**even** (`Quotient[5 + 3 I, 2] == 2 + 2 I`, ratio `2.5 + 1.5 I`),
so the fix reused a `round_half_even` helper, not C `round()` (ties away from
zero).

## One logical bug lives in every layer that reimplements the loop (2026-08-07)

Issue #52 was "Table/Do terminate on a `double` comparison, so they run away
near 2^63." The reported symptom was one builtin, but the same loop is
open-coded in **four** interpreter sites (`builtin_do`, `builtin_table`, Sum's
and Product's `expand_range`) *and* re-implemented twice more for speed — the
auto-compile fast path (`numloop_do_range`, a raw `int64 i += di` that overflows
and wraps) and the `Compile[]` VM (a counter register, checked by default but
*unchecked* under `RuntimeOptions -> "Speed"`, where the general path hung and
the unit path under-ran). Fixing only the interpreter would have left
`Do[s=s+1, {i, n-2, n}]` (which auto-compiles) still hanging. Lessons:

1. **When a bug is in a hot loop, grep for every reimplementation of that loop
   before declaring it fixed.** A perf fast path is a copy of the logic with the
   safety filed off; the same boundary bug is there by construction. Here one
   `grep "val <= max_val"` found the four interpreter copies, and asking "what
   *else* runs this loop" found the two compiled ones.
2. **Verify the compiled/auto-compiled layers empirically, one binary rebuild at
   a time.** My first "Compile hangs" reading was a *stale binary* (the
   subagent caught it: `iter.o` rebuilt, `numloop.o` not). After a clean rebuild
   the default `Compile[]` path was already correct — it bails on the checked
   overflow to the now-fixed interpreter. Only opt-in wrap mode still needed a
   code change.
3. **A hang is never acceptable, even in an opt-in "Speed" mode.** Wrapping a
   *value* is a coherent Speed-mode answer; wrapping a *loop counter* is a
   non-terminating loop. The fix (`IF_FORCECHK`) keeps only loop-control
   arithmetic checked, so value arithmetic still wraps.
4. **A fix that adds a per-iteration call to a hot loop must be measured against
   a same-machine baseline** (`git stash` the change, rebuild, time it — don't
   trust the PR's number from another machine). The extern helper cost ~19% on
   `Do[Null,{i,200000}]`; inlining the int64 fast path (BigInt arm out-of-line)
   put it back to flat. See [[project_numloop_integer_int64_path]],
   [[feedback_rebuild_main_binary_after_git_stash]].

## Build/verify (2026-08-08, pattern-matcher work)
- **The cmake test build lacks `-Werror=unused-function`; the top-level makefile has it.**
  A dead static helper (get_expr_head_borrowed, is_atom after refactor) let
  `match_stress_corpus_tests` build+pass via cmake while `make` (the main ./Mathilda)
  FAILED to compile match.o. Result: ./Mathilda stayed STALE and probes showed old
  behavior. ALWAYS `make -j` the top-level binary (not just the cmake test) after a
  src change, and remove now-unused statics. Verify the fix in ./Mathilda, not only
  in a cmake test binary.
- **bench_pack/bench_match are load-sensitive for sub-100us ops.** `Total int64`
  read 4.1x baseline while a concurrent valgrind+ctest+build ran; 1.4x (PASS) on a
  quiet machine. Don't run perf gates concurrently with heavy jobs, and re-run a
  bench "failure" isolated before treating it as a regression.
- **Encode expected values from real WL semantics, not intuition.** `Plus[x__]`
  auto-evaluates to `x__` (Plus of one arg), so `a+b+c /. Plus[x__] :> {x}` is
  `{a+b+c}`, not `{a,b,c}` — use `HoldPattern[Plus[x__]]` to capture summands.
  The "greedy vs shortest" default for leading `__` is shortest-first (WL-correct);
  Mathilda already matched. Put ordering-sensitive cases in an observations tier.
- **An unexpected MatchQ `False` may be a missing INPUT builtin, not a matcher
  bug.** `MatchQ[Table[Unique["s"],{n}], {___, _Symbol, ___}]` was False because
  `Unique` was unimplemented, so elements had head `Unique`, not `Symbol`.
  Diagnose the SUBJECT first (`Head /@ subject`, `Head[expr]`) before touching the
  matcher — the pattern was correct all along.
- **Top-level sequence-pattern coverage is per-construct.** `__`/`___` matched at
  the top level but `Repeated`/`RepeatedNull` (`p..`/`p...`) did not, and nested
  repeats route each repetition through the top-level path — so one gap silently
  broke `MatchQ[a, a..]` AND `{(a...)..}`. When adding a top-level pattern case,
  cover the whole family.
- **`AbsoluteTiming[f[x]]` on a non-Hold wrapper times nothing.** A `runCase[l,e]`
  helper evaluates `e` before the body runs, so timings read ~2µs (constant).
  `SetAttributes[runCase, HoldRest]` (or wrap the expr in `{ }` inside a Hold) to
  measure the actual work.
- **macOS valgrind "definitely lost: ~13,440B/420 blocks" is the libobjc baseline,
  not a leak.** Confirm the stacks are `realizeClassWithoutSwift` and that NO frame
  names our src before spending time; a heavy `Unique`/`Repeated` workload still
  matched the baseline byte-for-byte.

## Matcher: Condition-over-sequence-blank fix, its leak, and the WL head-to-head (2026-08-11)

- **`Condition` wrapping a sequence blank was matcher-broken.** `x__ /; test`,
  `x___ /; test`, nested `b___ /; c1 /; c2`, and `c:(b__ /; t)` matched ONLY a
  width-1 sequence — `MatchQ[{5,10},{b__/;Total[{b}]==15}]` was `False` (WL:
  `True`). `match_args_internal` peels Pattern/Shortest/Longest/Optional and
  strips PatternTest for sequence slots but never handled `Condition[seqblank,g]`
  → fell to the single-element path (`min_k=max_k=1`). Fix mirrors the PatternTest
  strip: strip Condition for a sequence/Repeated inner, evaluate the guard chain
  (`eval_seq_conditions`, inner `/;` first) once after binding. When adding a
  sequence-slot wrapper, check EVERY wrapper the peel loop handles.
- **`evaluate(expr_copy(x))` with the copy inlined LEAKS.** `evaluate()` borrows
  its arg (copies internally at eval.c:2148), so the temporary is orphaned.
  `guard_all_true` did this — leaking ~1 node per FAILED guard, i.e. per failed
  `/;` everywhere (matching/Cases/ReplaceAll/DownValues). Hold the copy in a var
  and free it. A per-attempt leak is invisible in correctness tests — **valgrind
  any new hot backtracking path**; watch the per-eval slope, not the total (the
  ~13.5KB/422-block libobjc baseline is constant).
- **`which wolframscript` returning nothing ≠ Mathematica absent.** It lives
  inside the app bundle: `/Applications/Mathematica.app/Contents/MacOS/wolframscript`
  (also `Mathematica_13_2.app`), not on PATH. Search app bundles before declaring
  a tool unavailable — I nearly shipped Case M as "Mathilda-only" when a full WL
  14.0 head-to-head was one `find /Applications` away.
- **The equal-sum-partition "stress test" IS exponential — in Mathematica.** WL
  14.0 goes geometric (reader's verbatim pattern 6.75s at N=20; distinct-block
  38s at N=120, 9s at m=6); Mathilda prunes it to polynomial/constant, 100×–
  135,000× faster, identical counts. Kill runaway `WolframKernel`/`MathKernel`
  with `pkill -9 -f` — a detached `&` wolframscript survives the Bash-tool 2-min
  timeout and its kernel children outlive `pkill -f wolframscript`.

## Evaluator: the four level-walkers share one overhead; the perf doc is untracked (2026-08-12)

- **`funcprog.c` has FOUR level-walkers with the same overhead: fix them as a
  family.** `apply_at_level`, `map_at_level`, `scan_at_level`, `mi_at_level` all
  (a) call `get_depth` per node — needed ONLY by a negative-level bound — and
  (b) descend the whole tree even when the spec targets shallow levels, so
  `f @@ l` / `f /@ l` / `Scan[f,l]` / `MapIndexed[f,l]` cost grew with element
  *depth*. The one fix for all: with a non-negative spec skip `get_depth`, and once
  `level > spec.max` share the subtree by an O(1) refcount bump (Expr trees are
  immutable) instead of descending + rebuilding. Map/Scan/`@@` then *beat* WL 14.0;
  MapIndexed lands ~1.2× (it also builds a `{position}` + 2-arg wrapper per element,
  which no short-circuit removes). When you optimise one walker, check the other
  three — they were all built the same way. The tell is a benchmark whose cost
  rises with element depth though `f` only touches level 1.
- **`spec.min >= 0` lets you drop the negative-depth OR-term entirely.** For a
  non-negative spec, `(-depth in [min,max])` is provably always false (depth ≥ 1 ⇒
  −depth ≤ −1 < 0 ≤ min), so the membership test collapses to the positive range and
  `get_depth` becomes dead — the safe guard for every one of these fast paths.
- **When the user says a working doc "should be untracked," keep it untracked —
  and it still gets updated.** `MATHILDA_EVALUATOR_PERFORMANCE.md` (and
  `benchmarks/52-*`) live in the tree unversioned on purpose; I add rows/results to
  them each turn for reference but never `git add` them, and commit only the code +
  `test_core_algebra.c` + the weekly changelog. Stage by explicit path, never
  `git add -A`, when the tree carries prior-session/untracked files.
- **WolframKernel is the head-to-head engine when wolframscript is absent.**
  `/Applications/Mathematica.app/Contents/MacOS/WolframKernel -noprompt -script f.m`
  runs WL 14.0 directly. Its `-script` `Print` quotes/`\`-escapes string literals
  and re-formats — emit **bare numbers in a fixed order** (both engines print those
  cleanly) and map them to labels by position; `Round[1.*^6 t]` gives integer µs
  with no float noise.

## Authoring Mathilda benchmark experiments (group E, 2026-08-12)

- **Verify a probe actually COMPUTES.** An early "fast" special-function probe used a
  `f /. {sym -> (...&)}` dispatch that silently failed to substitute, leaving
  `BesselI[0, <10^6 array>]` **unevaluated** — symbolic over a big array is instant, so
  it read as 0.15 s when the real cost is 22 s. Rule: when a probe looks suspiciously
  fast/uniform, check the RESULT head, not just the timing. Every experiment was then
  gated through a `.m`-vs-`.py` check-agreement + timing harness before trusting it.
- **`RandomReal[{0,1}, {n}]` (list dims) is UNPACKED; `RandomReal[{0,1}, n]` (scalar
  count) is packed.** A head with a vector kernel (Gamma) auto-packs either way; a head
  without one (BesselI/K) threads scalar-by-scalar on the unpacked list. Doesn't matter
  which spelling you use for AWARE heads; matters enormously for the ones you're trying
  to catch.
- **`FindRoot` holds its args** — a computed variable spec (`Transpose[{vars, starts}]`)
  must be wrapped in `Evaluate[]`, and the variables must be **plain symbols**
  (`Symbol["v"<>ToString[i]]`), never indexed `x[i]` ("system variable spec malformed").
  A `Module` around the `Symbol[]` generation recurses to `$RecursionLimit`; build the
  symbols/equations **inline** at top level instead.
- **DCT/DST normalization differs by type.** Mathematica FourierDCT/DST reconcile to
  scipy only per-type: DCT-1 = `dct(norm='ortho', orthogonalize=False)`; DCT-4/DST-1/DST-4
  = `norm='ortho'`; DCT-2 = ortho with `y[1:]/=√2` (index-0 special); DST-2 = ortho with
  `y[:-1]/=√2` (last/Nyquist special). DCT-3/DST-3 have no single scipy setting — leave
  them out rather than reconcile fragilely. Fourier = `fft2/√n`.
- **Use `benchOnce` for `N[expr,p]` cases** — the warm-up would let Mathilda's N[] result
  cache serve every timed rep for free (measure the cache, not the arithmetic).
- **Mathilda numerical gaps this surfaced** (targets, not lessons): generalized eig has no
  LAPACK path (symbolic char-poly); BesselI/K have no vector kernel; NullSpace on floats
  takes a non-machine path; NSolve/NRoots 60–110× slower than numpy companion-matrix;
  FindRoot/NSum under-deliver requested WorkingPrecision.

## Eigenvalues/Solve quartic radical form (2026-08-15)
- **Don't assume the output form — ask what the reference tool actually produces.**
  Reported: `NMinimize[Max[Re[Eigenvalues[matrix[c1,c2]]]]]` hangs. I hypothesized
  Mathematica returns `Root[]` objects and built a whole `Root[]`-default +
  Root-numericalization path. The user then pasted Mathematica's actual `obj`: a
  **compact nested radical**, not `Root[]`. The matrix's quartic is *biquadratic
  after depression* (`x -> x - b/4a`), so it solves in nested square roots.
- **Biquadratic-after-depression detection needs a symbolic zero test, not a literal
  one.** `solve_quartic_radical` (solvepoly.c) gated its biquadratic branch on
  `is_definite_zero(q)` — a literal Integer/Rational-zero check. A symbolically-zero
  depressed linear coefficient `q` (circulant-style matrices) was missed → the general
  resolvent-cubic branch ran: 9205 leaves AND numerically wrong (`q=0` ⇒ resolvent root
  `t=0` ⇒ `0/0` in `q/Sqrt[2t]`). Fix: `zero_test_decide(q) == ZERO_TEST_TRUE`.
- **Two quartic solvers exist with the identical bug**: `poly/solvepoly.c`
  `solve_quartic_radical` (Solve/Eigenvalues path) AND `radicals.c` `radical_quartic`
  (Root→radical path). Fix both.
- **Policy (per user): Cubics/Quartics default False (Root[] for the general case), but
  the always-solvable families always return radicals** regardless of the flag —
  binomials `a x^n+b`, quadratic-in-`x^m`, and biquadratic-after-depression quartics.
  Binomial/n-quadratic already fire *before* the Cubics/Quartics gate in the dispatch;
  the biquadratic quartic had to be explicitly ungated.
- **A compact radical evaluates ~20× faster than a `Root[]` per point** (arithmetic vs
  companion-matrix root-finding), which is why Mathematica is 0.2 s: same expansion, but
  compact radicals + compiled eval. Mathilda: infinite hang → 6.2 s.
- **Internal consumers that manipulate eigenvalues symbolically must request radicals.**
  `SingularValueDecomposition` builds a gram matrix and works its eigenvalues with
  `Sqrt`/rational idioms; under the new `Root[]` default it must pass
  `Cubics -> True, Quartics -> True` or it can't reduce.
- **git checkout HEAD -- <file> discards uncommitted work irrecoverably.** Reverted a
  large working change on a wrong hypothesis, then the user asked to keep it — had to
  re-apply from the conversation. Prefer `git stash` when a revert might be temporary.

## Solve review (2026-08-17)
- **Mathilda's `Function[m, ...]` does NOT close over `m` inside a nested pure
  function.** In the `.m` verifier, `AllTrue[samples, Function[m, scZero[expr /.
  (Rule[#, m] & /@ params)]]]` left a literal `m` (the inner `&` shadows the
  outer named var). Fix: use non-nesting `Thread[params -> m]`. Any `.m` helper
  that maps an inner function referencing an outer `Function` var will silently
  produce wrong substitutions — verify with a tiny probe before trusting it.
- **`<digit>Exp[...]` mis-lexes.** `3Exp[x]` reads the `3` as a float exponent
  (`3E...`), yielding `3.0 * ...`. Write `3 Exp[x]` (space) or `3 E^x`. Matters
  when authoring `.m` corpora/tests with transcendental coefficients.
- **A form-invariant back-substitution corpus beats FullForm string tests** for
  driving CAS development: it survives radical/ordering/spelling changes, and its
  ratcheting baseline (10 -> 0) is the progress dashboard. Clone the proven
  `test_intrat_corpus.c` idiom (fork-per-case + `.m` prelude + baseline gate).
- **Solve/Reduce boundary:** Solve returns explicit rules only. Single equation
  in many vars (`x y == 1 -> {{x -> 1/y}}`) IS Solve; inequalities, quantifiers,
  parameter case-splits, positive-dimensional *set descriptions* are Reduce.
  When adding a Solve capability, never emit conditions to make an answer
  "complete" — that crosses into (unimplemented) Reduce.
- **A parsed-but-inert option is a latent wrong-answer bug**, not a no-op:
  `Solve[x^2==2, x, Modulus->7]` silently returned the non-modular `±Sqrt[2]`.
  When wiring such an option, the non-handled shapes must *refuse* (unevaluated),
  never fall through to the default path.

## Build: GCC only, never clang (2026-08-19)
- **Mathilda is built with real GCC only — never Apple/LLVM clang** (user's firm
  rule). On macOS plain `gcc` is a clang symlink; clang gives a false "clean"
  signal because it misses the exact Linux/glibc warning classes the CI gates on.
  The makefile now HARD-ERRORs (was only a warning) if the selected compiler
  reports itself as clang — covering autodetect *and* explicit `CC=clang`. The
  tests `CMakeLists.txt` pins `CMAKE_C_COMPILER` to a real gcc before
  `project(... C)` and `FATAL_ERROR`s unless `CMAKE_C_COMPILER_ID == GNU`. The old
  `tests/build*` dirs were silently clang-configured (`.../CommandLineTools/.../cc`);
  removed so they reconfigure with gcc.
- **`make` here already uses Homebrew `gcc-16`, so a full local build reproduces
  the Linux GCC-only warnings** clang never emits. Two recurring classes clang
  hides: `-Wint-in-bool-context` (a `*`/`<<` product used as a bool, e.g. the
  zero-size guard `malloc(w*h ? w*h : 1)` — hoist the product into a local so the
  `?:` condition is a plain value) and interprocedural `-Wmaybe-uninitialized` on a
  heap buffer a loop fills before passing it as `const*` to a callee (GCC can't
  relate the loop trip count to the callee's reads on the len==0 path — fix with
  `calloc` instead of `malloc`, the house style from commit c62ba17a).
- **Sweep recipe:** `make clean && make -j8 -k 2>log; grep -E "warning:|error:" log`.
  A warning inside `src/external/` (e.g. stb `invalid_chunk`) is fixed by extending
  the `#pragma GCC diagnostic ignored` block in the *wrapper* TU (`src/imageio.c`),
  never by editing the vendored header.
- **macOS Accelerate + GCC needs `-flax-vector-conversions`.** Switching the test
  build to gcc exposed why tests had used clang: Apple's vecLib `vBasicOps.h`
  (Accelerate LAPACK path) passes Apple vector types to `_mm_*` intrinsics that gcc
  rejects as incompatible with `__m128i` (clang accepts them). The makefile already
  pairs its Darwin/Accelerate branch with `-flax-vector-conversions`; the tests
  `CMakeLists.txt` now mirrors it. Any macOS build path enabling Accelerate must carry
  this flag or `src/ml/pca.c` (and other LAPACK consumers) fail to compile under gcc.

## 2026-08-24 — Don't bake a "matches Mathematica" claim into code without a real transcript

**Correction:** `N[N[Pi, 100]]` was returning 100 digits; Sam reported it must
return a machine-precision number (bare `N[expr]` targets machine precision even
for an already-approximate argument). A prior session (2026-06-08) had done the
opposite on purpose — adding a `NumericSpec.preserve_inexact` flag, a regression
test, a spec paragraph, AND a book example/note, all asserting "N preserves the
precision of already-approximate numbers, matching Mathematica." That claim was
simply wrong about WL.

**Pattern:** a mistaken semantic belief is far more expensive when it is
*locked in* across code + tests + docs + book, because the test then *defends*
the bug and every doc *repeats* it. Before pinning any behavioral claim that
cites Mathematica/WL — especially precision, branch cuts, ordering, formatting —
verify it against actual WL output (or state it as an assumption to confirm),
not against intuition. When a "regression test" encodes a belief rather than a
observed-correct output, it is a liability.

**How to apply:** when fixing such a bug, hunt down every mirror of the wrong
claim (grep code, `tests/`, `docs/spec/`, `book/`, and harness memory) and
correct all of them in the same change; a half-corrected belief resurfaces. Here
that meant `src/numeric.{c,h}` + ~15 call sites, `test_numeric.c`,
`test_numeric_largearg.c`, `docs/spec/builtins/arithmetic.md`, the weekly
changelog, `book/chapters/math/arithmetic.tex`, and the memory note.

## 2026-08-29 — A new integration engine can silently change OTHER integrals' forms via DerivativeDivides

**Context:** added the exponential-tower dilogarithm engine `rt_cherry_dilog_exp`
(closes `Integrate[x/(-1+E^x),x]`). After registering it, `Integrate[Log[x]/(1-x),x]`
changed from the clean `PolyLog[2,1-x]` to an uglier (but still correct) equivalent
`-Log[x]Log[-1+x]+PolyLog[2,1/x]+Log[x]^2/2`.

**Root cause:** the cascade's DerivativeDivides stage runs BEFORE RischTranscendental
and substitutes `u=Log[x]`, turning the LOG-tower integrand `Log[x]/(1-x)` into the
exp-tower shape `-(u E^u)/(E^u-1)`. The new engine solved that at recursion depth 2, so
DerivativeDivides succeeded (it previously failed there and fell through to the direct
`rt_cherry_dilog` at depth 1, which gives the clean form). The new engine "stole" the
case through a substitution it was never meant to handle.

**Pattern:** a new engine placed anywhere in the cascade can be reached by EARLIER
methods' internal substitutions (DerivativeDivides `u=Log[x]`/`u=E^x`), changing the
answer FORM for integrals it was not designed for. The change is invisible to tests that
assert only "right head + diff-back 0" — both forms pass those.

**How to apply:** (1) gate a new special-function engine to the top-level integrand with
`g_integrate_depth > 1 → return NULL` (include `integrate.h`) unless it is specifically
meant to help nested recursion — mirrors the depth-≤1 `nonelem` gate. (2) When adding an
engine, diff a batch of ADJACENT integrals (same special function, the sibling tower)
against a stashed baseline binary, not just the target family. (3) Add at least one
EXACT-FORM regression assertion for the neighbours (`test_log_tower_unregressed`), since
head+diff-back checks cannot catch a form regression.

## RischNormanBlake — integrating over a radical field with Mathilda's own kernels (2026-08-30)

Building `Integrate`RischNormanBlake` (int_rnb.c, parallel Risch-Norman over y^m=q(x))
surfaced several traps when doing exact number-field linear algebra through the CAS
evaluator rather than a dedicated DomainMatrix:

1. **Cancel/Together/RootReduce do NOT cancel algebraic-constant common factors.**
   `Sqrt[3/2]/(Sqrt[3/2](x^2-2))` stays uncancelled; only the (nested-radical-slow,
   hang-prone) FullSimplify reduces it. So `Numerator[Together[resid]]` is NOT a
   polynomial when coefficients carry radicals, and CoefficientList mis-extracts.
   FIX: abstract every algebraic constant (Power[number, non-integer p/q]) to a fresh
   SYMBOL before Cancel/CoefficientList (Cancel happily cancels `s/s`), then substitute
   the constants back into the extracted coefficients before Solve.

2. **Solve DOES solve algebraic-coefficient linear systems** (over the field, unknowns
   may be algebraic) once the equations are clean. But Mathilda's `Quiet` is BROKEN
   (holds its arg, does not unwrap or suppress) — do not wrap Solve in Quiet; the
   per-call `Solve::svars` line is unavoidable and consistent with the Cherry engines.

3. **A monic squarefree routine drops the leading coefficient.** risch_squarefree_t
   returns monic Q_j; the radicand's constant c = q/∏Q_j^j (e.g. -1 for q=1-x^2) must
   be folded into the multiplication table on each m-th-power wraparound, or element
   arithmetic silently flips sign → a WRONG (not declined) integral.

4. **Verify numerically, not just algebraically.** The internal "equations satisfied"
   (RootReduce) check only certifies the linear system it was HANDED; it cannot catch a
   mis-built system (a field-setup bug). A high-precision numerical diff-back at a few
   rational points is the essential final gate — it caught the c=-1 sign bug that the
   algebraic check passed. FullSimplify diff-back is unusable (hangs on nested radicals).

5. **A cascade engine must not hang.** A single evaluate() (here a complex-place branch
   series for m>=3 — a root of a complex number) can run unbounded, and a between-call
   wall-clock budget cannot interrupt it. Guard structurally: skip non-real places for
   m>=3 (documented scope limit; case declines) AND keep the coarse budget as backstop.

## RischNormanBlake — the hangs were `Cancel` on `I` + a symbol, not the residue tier (2026-08-30, v0.122)

The reported "struggles / exceedingly slow / slow to fail" for `Method ->
"RischNormanBlake"` was diagnosed by measuring, not guessing, and the culprit was
NOT where it looked:

1. **`Cancel`/`Together` hang on `I = Complex[0,1]` when a symbolic unknown is also
   present.** `Cancel[g (I√2 x + x^3)/((x^2+1)^2(x^4+1)) + ...]` runs unbounded;
   the same without `I`, or `I` without the symbolic `g`, is instant. This — inside
   the parallel-solve accumulation of `int_rnb.c`, NOT the residue/logand tier
   (those were <0.2 s) — was the whole hang on every complex-pole integrand. Fix:
   linearise `Complex[a,b] -> a + b RNB$I0` (opaque symbol) before the accumulation,
   restore `RNB$I0 -> I` at equation extraction. Sound because `I` carries only
   `I^2 = -1`. Now `(x^2-1)/((x^2+1)√(x^4+1))` solves (conjugate complex logs).

2. **Do NOT abstract radical constants before the accumulation.** `Sqrt[6]` and
   `Sqrt[2] Sqrt[3]` are equal; mapping them to unrelated opaque symbols makes the
   linear system inconsistent (`sol -> {}`) — it silently broke the genus-0 paper
   example (√2,√3,√6). Abstract radicals only at equation extraction (post-
   accumulation), where the evaluator has already combined equal products. `I` is
   the exception (single relation, no composites).

3. **`TimeConstrained` interrupts an over-budget `Series`/`NullSpace`/`Cancel` where
   the cooperative `clock()` poll can't** (a poll before a call cannot stop a call
   already in flight). Cap each heavy number-field call with `TimeConstrained[e, t,
   sentinel]`, latch an abort flag on timeout, and poll it in the tier's loops. But
   a single 12 s hang made of many sub-cap calls needs a deadline poll BETWEEN the
   per-logand sub-operations too — capping each call is not enough on its own.

4. **Measure the phase before fixing.** The debug builtins (`RNB`Residues`,
   `RNB`Logands`) time the exact tier in isolation; env-gated `fprintf` markers +
   `fflush` (stderr is lost on SIGKILL otherwise) localise the hang to the exact
   `eval_*` call. Every fix above followed a measurement that contradicted the prior
   hypothesis.

## DSolve (M0) — valgrind leak signature is pre-existing Integrate noise (2026-08-30)

When leak-checking `DSolve`, most of what valgrind attributes to a `dsolve_*`
frame is a **pre-existing interpreter leak**, not a DSolve ownership bug. How the
investigation converged:

1. **Baseline-subtract, don't read raw totals.** macOS valgrind reports a fixed
   `definitely lost: 13,608 bytes / 423 blocks` at shutdown regardless of
   workload (symbol table / interned names never freed at exit). A DSolve-free
   script (`Integrate[Sin,x]; Solve[...]; D[...]`) reports the identical number,
   so only the *delta* over baseline is real.
2. **Per-method isolation localises it.** Running each method 100× separately:
   `Separable`, `Quadrature`, and the decline path are byte-identical to baseline
   (clean). Only `LinearFirstOrder` leaks — and only because in the other tests it
   *declines early* (order != 1 or non-affine RHS) and never runs its success path.
3. **-O0 -fno-inline to get real stacks.** At `-O3`, every `ds_*` helper inlines
   into `eval.h:137` (`eval_and_free`), hiding the source line. Recompiling just
   `dsolve_linear1.o` / `dsolve_common.o` at `-O0 -fno-inline` and relinking made
   valgrind point at `dsolve_linear1.c:57` = `ds_integrate(...)` on
   `∫ E^x a Sin[x] dx`.
4. **Reproduce without the caller.** `Integrate[E^x a Sin[x], x]` run 20× with
   **no DSolve at all** leaks the *identical* 16,800 bytes / 480 blocks. So the
   leak lives in the `Integrate` engine on that integrand, surfaced through DSolve.

DSolve's own allocations are balanced (the sub-method files follow the res-ownership
contract; parse/verify/fit/assemble free every intermediate). Lesson: for a new
builtin that composes existing engines, valgrind a *baseline that runs the same
sub-engines without the new head* before blaming the new code — and use
`-O0 -fno-inline` on just the suspect object to defeat inlining that erases the
call site.

### DSolve M2 addendum — pre-existing leaks are per-*call*, so composition amplifies them

The M2 const-coeff **inhomogeneous** path (variation of parameters) leaked far
more under valgrind than M0/M1 (35 KB direct / 176 KB indirect over 30 calls vs
~baseline). Same investigation shape confirmed it is all pre-existing: the leak
stacks (via `-O0 -fno-inline` on `dsolve_constcoeff.o`) point *inside*
`ds_solve` / `ds_simplify` / `ds_is_zero`, never at my `var_params` / `build_matrix`
/ `dv` allocations. A standalone `Solve+Simplify+Det+Integrate+PossibleZeroQ` ×30
(no DSolve) already leaks +10 KB direct / +48 KB indirect over baseline. The
reason DSolve's delta is *bigger* than that one-each standalone: a single
const-coeff solve calls Solve once, Det ×3, Integrate ×2, and ~30 zero_test calls
(coefficient `ds_free_of`, multiplicity, dedup, verify) — each leaks a little,
internally. Lesson: `Solve`, `Simplify`, `Det`, `Integrate`, and `zero_test` all
leak per call; a head that composes many of them inherits the sum. Not the new
code's bug — but keep the zero_test/Simplify call count down where free (e.g.
`ds_free_of` already short-circuits on a syntactic absence before D+zero_test).

## DSolve M4 — a wrong Integrate result can pass verify (guard the sub-result)

`DSolve`ReductionOfOrder` reduces `y''==x(y')^2` to `p'==x p^2`, correctly solves
`p = 1/(C[1]-x^2/2)`, then needs `y = Integrate[p, x]`. But
`Integrate[1/(C[1]-x^2/2), x]` returns **0** (a pre-existing Integrate bug on a
rational integrand with a symbolic parameter — `Integrate[1/(C[1]-x), x]` is fine,
the quadratic-denominator-with-symbol case is not). The degenerate `y=C[2]` that
results then **passes back-substitution verify**, because a constant trivially
satisfies `y''==x(y')^2`. Lesson: when a method composes a sub-result from another
engine (here `Integrate`), verifying the *final* residual is not enough — a
sub-engine that returns a wrong-but-plausible answer can produce a
wrong-but-verifiable solution. Guard the sub-result directly: ReductionOfOrder now
requires `D[Integrate[p,x], x] == p` and declines otherwise (honest "unevaluated"
instead of a wrong trivial solution). The underlying Integrate bug is pre-existing
and out of scope for the DSolve work.

## DSolve M6 — arbitrary functions break zero_test sampling AND crash D-of-Function

First-order linear PDEs (method of characteristics) produce a general solution
with an *arbitrary function* C[1][xi] (xi the characteristic). Two evaluator
limitations surfaced:

1. **zero_test hangs/crashes on C[1][...].** The Schwartz-Zippel sampler tries to
   substitute a random rational for the symbol `C`, building a malformed
   `Derivative[1][C[1]][...]` term. PDE verify therefore first substitutes a
   *concrete* test function (`C[1][z_] :> Sin[z]`) so the residual is concrete.
2. **D[Function[{x,y}, ...C[1][...]...]][x,y] segfaults.** The evaluator does not
   reduce a 2-variable pure-function derivative and crashes when an arbitrary
   function is inside. So PDE verify substitutes the derivative TERMS with
   D[body, v] directly (which reduces) rather than substituting u -> Function; and
   the user-facing verify pattern must reduce the Function application first
   (`u[x,y] /. sol`) and differentiate the resulting body, never
   `D[u[x,y],x] /. u->Function`. `D[Function[{x,y},x^2+y][x,y],x]` (no arbitrary
   fn) is fine — the crash is specific to the arbitrary function inside.

Both are pre-existing evaluator/zero_test bugs, out of scope for DSolve; DSolve
works around them and produces correct, stable results (transport, `3u_x+5u_y==x`,
`u_x+3u_y+u==1` all match Wolfram).

## DSolve — was HoldAll, now just Protected (RESOLVED 2026-08-31)

DSolve was originally `ATTR_HOLDALL` (the plan's "equations/conditions must stay
formal"). Consequence, surfaced while writing stress tests: `eq = y'[x]==...;
DSolve[eq, y, x]` **declined** — HoldAll held the first argument, so DSolve
received the *symbol* `eq`, not its value, and `dsolve_parse` saw a bare symbol.
A `Do[Module[{eq}, eq=...; DSolve[eq,...]], ...]` loop that mass-declined looked
like a solver bug for ten minutes — it was the harness. **Fix:** HoldAll was
removed from DSolve *and* every `DSolve`<Method>`. (Attributes are now just
`Protected` — `ReadProtected` was removed system-wide the same day, since Mathilda
is fully open source and never hides a symbol's definition.) HoldAll was never
needed: with the dependent
function undefined, `y'[x] == a Sin[x]` and `y[0] == 5` evaluate to unevaluated
`Equal[...]` on their own, so equations reach the solver formal without holding —
and the D→Derivative fold that `dsolve_parse` needs happens under normal
evaluation anyway. Guarded by `t_not_holdall` (`FreeQ[Attributes[DSolve],
HoldAll]` + a `Module`-held equation that must solve). Lessons that still hold:
(1) when a stress loop over a *genuinely* HoldAll head (Table, With, …) declines
or mishandles *everything*, suspect the harness (held variable), not the method —
reproduce one case inlined first; (2) don't reach for HoldAll on a head that
consumes equations/rules unless a value would actually be lost — symbolic
equations survive evaluation on their own.

## DSolve 1a/1d — verify residual AND Head (a declined DSolve gives a vacuous PossibleZeroQ True)

A stress helper that only checks `PossibleZeroQ[(residual) /. DSolve[eqn,...][[1]]]`
is unsound: if DSolve *declines*, `DSolve[...][[1]]` is `Part` of an unevaluated
`DSolve[...]`, the `/.` matches nothing, the residual stays symbolic, and
`PossibleZeroQ` of a free-symbol expression returns `True`. So "verified" can mean
"never solved". `check_solves` therefore asserts `Head[DSolve[eqn,y,x]] === List`
*first*, then the residual. (Same trap made a declined `(x+2y)^3` print
`verify: True` during probing.)

## DSolve M8 — system forward-substitution collides constants unless parked in a private head

`TriangularSystem` solves a coupled-triangular system by solving one function,
substituting its solution *forward* into the remaining equations, then solving the
next. The trap: the solved function's arbitrary constant is `C[1]`, and the scalar
engine that solves the *next* equation *also* emits its integration constant as
`C[1]` — so `{y'==0, x'+y==0}` came out `x -> C[2] - C[2] t` (both `C[1]`s merged)
instead of `C[2] - C[1] t`. Back-substitution catches it (`x'+y = C[1]-C[2] ≠ 0`),
which is exactly why the M8 tests verify residuals, not just `Head === List`.
`GeneratedParameters -> KK` does **not** fix it: DSolve renames *every* `C[k]` in
the result to `KK[k]` at the end, including the forcing constant, preserving the
merge (`DSolve[x'==-C[1], x, t, GeneratedParameters->KK]` → `KK[1] - KK[1] t`). The
fix: park each solved body's constants in a private head (`DSolve`sysK`) disjoint
from `C[]` *before* substituting forward, so the next scalar solve's fresh `C[k]`
can never alias them; remap `sysK[k] -> C[k]` contiguously only at the very end.
General rule: whenever a solved sub-result is fed back into an engine that
regenerates same-named symbols, isolate the two namespaces during the overlap.

## DSolve — realify a Jordan-built solution with a targeted Cosh+Sinh rule, not spectrum branching

Building `e^{Ax}` from `JordanDecomposition` yields complex exponentials for complex
spectra (need realifying) and, for a *real repeated* eigenvalue, a body that
`Simplify` rewrites as `(Cosh[x]+Sinh[x])^2 · poly` rather than `E^{2x} · poly`
(Simplify prefers the hyperbolic form once a polynomial factor is present, though
it folds the bare `(Cosh+Sinh)^2` to `E^{2x}` fine). One universal normalizer
handles both without detecting the spectrum: `Simplify[ComplexExpand[·]] //.
{Cosh[a_]+Sinh[a_] :> E^a}` — `ComplexExpand` leaves real exponentials alone and
turns `E^{i β x}` into Cos/Sin, and the rewrite folds any Simplify-introduced
hyperbolic exponential back to `E`.

## DSolve M5 — Derivative[k][Function[{x}, SeriesData]][x] evaluates to 0 (verify must use D[body] directly)

The evaluator does **not** reduce the pure-function derivative of a SeriesData
body: `Derivative[2][Function[{x}, SeriesData[...]]][x]` returns `0` (not the
term-by-term `D[SeriesData,{x,2}]`, which *does* work when applied to the
SeriesData directly). Consequence: the substrate `dsolve_verify_body`, which used
to substitute `y -> Function[{x}, body]` and let the evaluator reduce
`Derivative[k][y][x]`, computed a wrong residual for a series body (the y'' term
vanished), so `zero_test` saw a nonzero residual and **dropped every valid
Frobenius/PowerSeries solution**. Fix: verify by substituting each derivative term
`Derivative[k][y][x] -> D[body,{x,k}]` and `y[x] -> body` directly — equivalent
for elementary bodies, correct for SeriesData. Same trap on the *test* side: a
series solution cannot be checked with `(resid) /. DSolve[...][[1]]` (that routes
through `y->Function`); instead extract `b = y[x] /. sol` (application works) and
check `PossibleZeroQ[D[b,{x,2}] + ... ]`. This mirrors the M6 PDE-verify workaround
(D of a Function with an arbitrary function inside also misbehaves).

## DSolve M5 — zero_test hangs on Erfi[I·(irrational)·x]; fold to I Erf[z] before returning

Kovacic's second solution `z2 = z1 ∫ 1/z1²` for an `Exp[poly]` solution produces
`Erfi[I ...]` (e.g. `∫Exp[-2x²]/x² = -E^(-2x²)/x + I√2√π Erfi[I√2 x]`). Leaving that
in the returned body makes the substrate verify hang: `zero_test`'s Schwartz-Zippel
sampler substitutes a rational for `x` and cannot cheaply evaluate
`Erfi[I·√2·(rational)]` (a complex irrational argument) — it spins to
`$IterationLimit`. Curiously `Erfi[I x]` (rational scaling, the `x²+3` case)
sampled fine, so the bug only surfaced at `a≥2`. Fix: in `realify`, rewrite
`Erfi[I z_] :> I Erf[z]` (and `Erf[I z_] :> I Erfi[z]`) so `I·Erfi[I z]` collapses
to a real `Erf[z]` (no `I`, real argument), which `zero_test` decides instantly.
General rule: a symbolic result that must pass `zero_test` should be pushed to a
real, sampler-friendly form (no `SpecialFn[I·irrational·x]`) before it is returned.

## DSolve M5 — Kovacic via Riccati-ansatz (not exponent tables); apparent singularities + Case-2 numeric verify

The classical Kovacic exponent-table algorithm is error-prone to reproduce, and a
subtly-wrong version silently finds *nothing* (candidates all fail verify) — useless,
not wrong. A **Riccati/undetermined-coefficient** construction is transparent and,
because Case-1 answers are elementary and back-substitution-verified, safe: posit
`ω` = polynomial part (degree from order at ∞) + principal part over the irreducible
factors of `denom(r)`, `Solve` the coefficients of `ω'+ω²-r == 0` (Numerator of the
Together, `CoefficientList`, drop the `0==0`/`True` rows or Solve chokes). Two gaps
the naive ansatz misses: (1) **apparent singularities** — `ω` can have a simple pole
with residue 1 at a point where `r` is regular (the pole cancels in `r`), e.g.
`z''=(x²+3)z → x Exp[x²/2]`; capture them for polynomial `r` via `z = P Exp[∫ω_base]`,
`ω_base` = polynomial part of `±√r`, `P` a polynomial of the *determined* degree
`d = −[R₂]_{m−1}/(2c_m)` solving `P''+2ω_base P'+R₂P == 0`. (2) **Case 2** answers are
degree-2 algebraic, so `zero_test` can't decide the residual — verify **numerically**,
and remember the residual is linear in `C[1],C[2]`: substitute the constants
(`(1,0)` and `(0,1)`) before `N[Abs[...]]`, otherwise it stays symbolic in `C[k]` and
never reduces to a number (the candidate is correct but wrongly rejected). Gate the
whole method on `PolynomialQ` (r ∈ C(x)) so transcendental `r` declines fast to
Frobenius instead of feeding `CoefficientList` a non-polynomial.

## DSolve stress tests — target-solution forward generator + Head===List guard; engine leak is a one-time 13.6KB baseline

Building DSolve stress families by enumerating a raw coefficient grid (e.g.
`y' + p y == q` over p,q lists) silently produces out-of-domain cases: `y' + x y ==
Sin[x]` needs `∫Sin[x] Exp[x²/2]`, which is non-elementary, so LinearFirstOrder
correctly declines — and the test fails, not because DSolve is broken but because the
generator wandered outside the method's proven domain. Two robust techniques instead:
(1) **forward-generate from the answer** — pick the spectrum (ConstCoeff char poly /
Euler indicial poly), a potential (Exact: `M=Φ_x, N=Φ_y`), or a **target solution**
(`LinearFirstOrder`: choose `yt`, set `q = yt' + p·yt`, so the integrating-factor
integral `∫μq = μ·yt` is elementary *by construction* — this even makes `p=x, yt=Sin[x]`
solve, because Integrate recovers the constructed antiderivative). (2) Where a family
is genuinely invertibility-picky (`Homogeneous` needs the separated integral to invert
explicitly — only a subset of rational-homogeneous RHS solve), curate a confirmed
in-domain list rather than a dense grid. **Always guard `Head[...] === List` before the
residual `PossibleZeroQ`**: a declined DSolve leaves `[[1]]` symbolic, the residual
doesn't substitute, and `PossibleZeroQ` returns True *vacuously* — so a decline would
masquerade as a pass. Validate every generated case against the built `./Mathilda`
(`-file` script printing `Head===List` and the residual) *before* writing the C test.

DSolve's valgrind "definitely lost" is a **one-time engine baseline of ~13.6KB**
(`13,608 bytes in 423 blocks`) from Integrate/Solve/Simplify internal caches, **not**
per-call growth: a stock `./Mathilda` running only *three* DSolve calls already reaches
that exact total, so it does not scale with the number of stress cases. macOS valgrind
is far too slow (~30–50×) to run a 200-call stress binary to completion; verify the
baseline with a tiny 3-call `-file` script instead of timing out on the full binary.

## DSolve decline gaps: escalate a too-weak decision procedure, let the back-substitution verify be the gate

Two DSolve methods declined on families they should solve, and both root causes
were a decision procedure applied too strictly, not a missing algorithm:

- **ReductionOfOrder** guarded `∫p` with `D[∫p]==p` via `zero_test_decide`, which
  cannot reduce a correct-but-unsimplified antiderivative (`Integrate[Tan[x+C]]`'s
  multi-`Log` form; `1/(C(1+x²/C))` from `Integrate[1/(C+x²)]`). Fix: escalate the
  guard to `PossibleZeroQ` (numeric sampling) — the same way `integrate_derivdivides.c`
  gates its antiderivatives. Safe because a genuinely wrong antiderivative
  (`Integrate->0`) still fails as `-p`, and `dsolve_run`'s per-branch
  back-substitution verify (`dsolve_verify_body`) is the authoritative backstop.
- **Homogeneous** built `∫1/(F(v)-v) == Log[x]+C` and `Solve`d, which fails on a
  sum-of-logs. Fix: exponentiate to the algebraic relation `Prod g_i(v)^{c_i} ==
  C[1] x` (`E^intV //. {E^(a+b):>E^a E^b, E^(c Log[g]):>g^c}`), then **clear
  fractional exponents by raising both sides to a small power `d ∈ {1,2,3,4,6}`**
  (`PowerExpand[form^d] == (C[1] x)^d`) and `Solve` — Solve cracks the integer-
  exponent rational equation (`Root` branches) but chokes on the `^(3/2)` radical.
  Spurious roots from the exponentiation are the `d`-th-roots-of-unity sheets,
  i.e. the SAME solution family (absorb into `C`), so they verify too; any that
  don't are dropped by the per-branch verify. The transcendental (ArcTan) subset
  leaves an `E^ArcTan` factor no `d` clears → declines (would need implicit output).

General pattern: when a symbolic gate blocks a correct answer, prefer *escalating
to a permissive test + relying on the final verify* over tightening the algebra.
`dsolve_run` filters branches (keeps each unless its residual is decidably
non-zero), so a method may return extra candidates safely.

**Valgrind per-call-leak test:** DSolve's `definitely lost` is a one-time engine
baseline that varies with *which* sub-engines a run touches, so a single
before/after byte count is not apples-to-apples. To prove a new allocation-heavy
C helper has no per-call leak, run the SAME solve 1× and N× under
`valgrind --leak-check=summary` — identical `definitely lost` (here 13,440 bytes
for both 1× and 6×) means zero per-call growth. See
[[project_dsolve_valgrind_engine_baseline]].

## DSolve implicit solutions: a parallel run path, verified by implicit differentiation

When a first-order ODE's general integral G(x,y)==C cannot be inverted for y (a
transcendental relation — the ArcTan log-spiral homogeneous family, e.g.
y'==(x+y)/(x-y)), don't overload the explicit `y[x] -> body` pipeline (verify /
fit / assemble all assume an explicit body to substitute and differentiate). Add
a PARALLEL path (`dsolve_run_implicit` + `dsolve_method_builtin_implicit` in
dsolve_common.c): the try-fn returns the LHS G (meaning G == C[1]); verify by
IMPLICIT DIFFERENTIATION — from d/dx[G==C]=0 the ODE forces y' == -G_x/G_y (get
the partials by substituting y[x]->Y, then D w.r.t x and Y), substitute that y'
into the residual, keep unless decidably non-zero (same permissive policy as
dsolve_verify_body). Fit an IC y[x0]==y0 as C = G(x0,y0). Assemble
`{{ G(x,y[x]) == C[1] }}` — an Equal branch, NOT a y[x]->rule. Run it AFTER the
explicit method (explicit is preferred whenever the inverse exists), both in the
auto cascade (before the series fallback) and as the pinned-method fallback
(builtin_dsolve_homogeneous tries explicit then implicit; dsolve_parse borrows
`res`, so calling two method-builtins on the same res is safe).

Testing an implicit (Equal) branch: the standard `residual /. sol[[1]]` idiom does
NOT work (the branch is an Equal, not a Rule). Verify by implicit differentiation
in the test language: `PossibleZeroQ[D[eq[[1]]-eq[[2]], x] /. y'[x] -> rhs]` where
`eq = DSolve[...][[1,1]]`. And watch for OWN earlier decline assertions that a
new solver capability makes obsolete: t_homogeneous_algebraic asserted the
transcendental case stays `Head==DSolve`, which broke once it solved implicitly —
update the assertion, don't just make the feature avoid the test.
See [[project_dsolve_decline_gap_verify_gated_fixes]].

## DSolve Kovacic stress hardening — generalize the algorithm, but check the corpus is actually elementary

Triaged a Kovacic stress corpus and built general fixes (full Case-1 with
higher-order poles + growth-at-∞, Bessel-reducible recognizer, denom-degree hang
gate, quiet speculative integrals, shifted-ordinary-point Frobenius). Key traps hit:

1. **The motivating examples weren't elementary.** In[1] (Kovacic's OWN paper
   example) and the `x^4 y''+…` example were framed as the crown-jewel closed-form
   targets. After implementing full Case-1: In[1] finds y1 but its 2nd solution is
   genuinely non-elementary (Risch-decided nonelem), and the x^4 example has
   irrational pole exponents (√2) → not Case-1 at all. Both correctly stay graceful
   series. Lesson: before claiming "this should be a closed form," verify the 2nd
   solution's reduction-of-order integral is elementary AND the local exponents are
   rational — don't assume from surface structure. Prove a new solver capability on
   a CONSTRUCTED case (`y''−(x²+3/(4x²))y==0` completely reducible) rather than the
   ambiguous corpus example.

2. **`b` uses `([√r])²`, not the raw √r Laurent series.** They agree at a pole for
   ν=2 but DIVERGE at ∞ for ν′=1 (raw → wrong d=3, `([√r]_∞)²` → right d=2). This
   single constant is the difference between finding and missing the solution.

3. **Lifting a decline gate can re-expose a downstream hang.** The old Case-1c
   δ≥2 restriction happened to exclude growth-at-∞ equations, which route through
   reduction-of-order integrals that produce Erf/Erfi with complex args →
   Simplify/zero_test hang. Lifting δ≥2 without a `has_hang_special` guard turned a
   Case-2-solvable equation into an infinite loop (m5 stress went 7s → 60s timeout).
   Guard the NEW path's failure modes, don't just widen the entrance.

4. **Numeric independence, not Simplify.** Checking two candidates independent via
   `ds_simplify(ya/yb)` is the exact radical/exp Simplify blow-up the code already
   avoids elsewhere; use `ds_d(ya/yb)` sampled numerically instead.

5. **Pinned-method contracts.** The shifted-ordinary-point series must be
   cascade-only (auto DSolve), NOT in `dsolve_frobenius_try` — the pinned
   `DSolve`FrobeniusSeries` builtin shares that fn and has `P->method==NULL` too, so
   gating on method doesn't distinguish it. A separate `_shifted_try` in the auto
   branch keeps the pinned "series about origin, else decline" test green.

See [[project_dsolve_kovacic_stress_hardening]],
[[project_dsolve_recognizer_sign_error_passes_permissive_verify]].

## DSolve — Chini reduction (b), x^a y^b exact, and the leaked-`1/0` triage (2026-09-01)

Triaging two DSolve failures that printed `Power::infy: 1/0` then returned
unevaluated (`y'==-x E^-x - y + x E^(2x) y^3`; `(x y-2x)y'==y-y^2+3x^2 y^3`).

1. **A leaked `Power::infy` from a classifier is usually a *wrong* answer, not
   just noise.** The Bernoulli/Chini exponent guard tested `nexp = Y Q_Y/Q` with
   `FreeQ[·,x]` BEFORE reducing it. `Q` is stored unexpanded, so `nexp≡3` still
   contained `x` textually → `ds_free_of` fell to the numeric sampler → a sample
   point FP-cancelled `Q` to `0.0` → `0^(-1)` (the leaked message) → the resulting
   `ComplexInfinity` was read as "definitely non-zero" → the constant exponent
   looked x-dependent → the valid equation was rejected. Reduce candidate
   expressions BEFORE a free-of/zero-test guard, never after.

2. **Reduce with `Cancel`, not `Simplify`, on a hot decline path.** The guard runs
   on EVERY equation reaching Bernoulli/Chini classification. `Simplify` there
   hangs on a symbolic radical ratio (`y'==Sqrt[y^4+K]`, fed in by
   `AutonomousReduction`'s recursion) — a 27.9s test suite blew past its 60s
   `alarm()`. `Cancel` (rational-GCD) still collapses the genuine constant
   exponent and is cheap on the radical case (it treats `Sqrt[…]` as a generator).

3. **A new speculative `Solve`/`Integrate` in a cascade method is a cumulative
   cost across the whole suite, not just its target.** The `x^a y^b` exact factor
   called `ds_solve` on a sampled system for every equation reaching Exact without
   `μ(x)`/`μ(y)` — including the radical systems from the autonomous recursion,
   where `Solve` is slow. Gate it to `PolynomialQ[M]`/`PolynomialQ[N]` (the method
   is a polynomial-ODE tool anyway). Verify suite *timing* against pre-change
   (stash+rebuild), not just pass/fail — a global `alarm(60)` turns a slowdown
   into a spurious "hang".

4. **Bisecting a self-inflicted regression:** stash → rebuild → confirm the test
   passed pre-change; restore → disable one suspect (here `if (0) …` on the new
   call) → re-time. Isolated the entire overhead to one function in one build.

5. **Two reductions for one method.** Chini has (a) reduce-to-autonomous
   (`y=f^(-1/(n-1))u`, needs B,C const) and (b) linear-term removal
   (`y=e^(∫g)w` → separable when `R/P` const) — different solvable sub-classes.
   Add (b) as a fallback after (a) in the shared `dsolve_chini_first_integral`
   (Abel benefits too); every branch is implicit-verify gated, so it is safe.

See [[project_dsolve_chini_linremoval_and_xayb_exact]],
[[project_dsolve_cancel_not_simplify_on_classifier_guard]].

## Benchmarking ListGradient vs numpy (2026-09-01)

1. **A corrupted head silently measures the pack gate, not your op.** The perf
   driver built calls with `"ListGradient[d]".replace("d","data")`, which also
   hit the `d` in "ListGra**d**ient" → `ListGradataient[data]`. That undefined
   head is not on `pack.c`'s AWARE list, so the transparency gate MATERIALISED
   the 10^6-element packed array into boxed Exprs — I was timing 117 ms of
   materialisation, not the ~6 ms gradient. Lesson: never substring-replace an
   identifier that can occur inside another token; and a "numeric op" that clocks
   ~100+ ns/element on a packed array is usually the gate materialising, not the
   kernel. Cross-check any suspicious number against a direct single-expression
   `AbsoluteTiming` before trusting a harness.
2. **Don't run `make -j8` (or any heavy job) during a timing sweep.** A
   concurrent rebuild inflated every Mathilda time ~6× on this 8-core box. Timing
   runs must have the machine to themselves; take `Min` over several blocks.
3. **Full-precision round-trip Mathilda→Python.** `NumberForm[x, 20]` emits ≥17
   sig digits; Python parses after turning Mathematica scientific `a*10^(b)` into
   `a e b`. Have Mathilda print BOTH the input and its output at full precision so
   numpy consumes the *identical* input — no fragile Python→Mathilda transfer.
4. **To BEAT numpy on a buffer kernel it is loop structure, not the numerics.**
   numpy.gradient's Python is a thin wrapper; its hot loop is vectorised C, so
   "we're in C" is not enough — you must actually emit SIMD. The gap was entirely
   the `inner=1` shapes (1-D, strided axis) failing to vectorise. The fix, in
   order of impact: (a) `restrict` on the src/dst params so the compiler knows
   they don't alias (without it the axpy won't vectorise); (b) restructure the
   interior from element-outer/tap-inner (scalar, per-element `lg_stencil()`
   call) to **tap-outer contiguous axpy** over the interior block — one straight
   `dst[i] (+)= w*src[i+off]` pass per tap, which the compiler turns into SIMD
   FMA exactly like numpy's `a*f[:-2]+b*f[1:-1]+c*f[2:]`; (c) **fuse** the common
   small windows (m=2,3) into a single unrolled pass to cut memory-write traffic;
   (d) for multi-axis, build the stacked rank-(k+1) output **directly** rather
   than making N arrays and letting the pack gate copy them together (that copy
   was ~3× the kernel on a 1000². Diagnose it with `NDArrayQ[wholeResult]==True`
   and `both >> sum-of-per-axis`). Net: 1-D 10⁶ went 9.7→0.88 ms, from 3.4×
   slower to **4.3× faster** than numpy; every 1-D/2-D/3-D shape now 1.6–4.3×
   faster. The Fornberg weights were never touched.

## Alias builtins need their own docstring (2026-09-01)

When registering an alias builtin that shares a C function with a canonical one
(e.g. `DSolve`LieGroup` → `DSolve`LieSymmetry`), do NOT `symtab_set_docstring`
the alias with the canonical method's verbatim text — `?alias` then prints a
docstring whose first token names the *other* symbol, which reads as a bug.
Give the alias a one-line docstring that identifies it as an alias and points to
the canonical name (`"X is an alias for Y — see Y."`). Caught by the user on
`?DSolve`LieGroup`.

## A leak's reported file:line names where the block was BORN, not where it was dropped (2026-09-02)

The "Integrate engine per-call leak (integrate.c ~920/256)" from the prior
session turned out to live entirely in **`TimeConstrained`** (`builtin_time_constrained`,
`src/core.c`), not `integrate.c`. The valgrind allocation stacks pointed at
`integrate.c:920` (try_risch) and `:256` (try_weierstrass) because those are
where the leaked `Expr` nodes were *allocated* during sub-evaluation — but the
lost reference was dropped in the `TimeConstrained[...]` wrapper that the
`Integrate` Automatic cascade's Goursat stage puts around every attempt.

Method that localized it (reusable for any cascade/interpreter leak):
1. Reproduce with a **1×-vs-6× valgrind `-file` diff** of the LEAK SUMMARY; the
   per-call delta is the signal, the fixed one-time dyld/objc noise cancels.
   Distinguish the ONE big leaked *tree* (`N (D direct, I indirect) bytes`) from
   bare nodes — the indirect children hang off one root, so it's fewer distinct
   bugs than the raw block count suggests.
2. Per-call stacks VARY (eval-clock/recursion-depth dependent), so exact-stack
   diffing misses them — bucket by subsystem instead.
3. **Bisect the cascade with an env-gated stage limiter** (`MTH_INT_STAGES=N`
   wrapping each `try_*` in the `METHOD_AUTOMATIC` switch): clean at N, leaks at
   N+1 ⇒ stage N is the culprit. This beats reading stacks.
4. Test the isolated `Method -> "..."` entry: if it's clean but Automatic leaks,
   the leak is cascade-interaction-specific (here: Goursat's `_try` entry wraps
   in `TimeConstrained`; the `Method` entry uses `_full`, a different path).
5. Confirm the shared-utility root by an env bypass (`MTH_GS_NOTC` skipped the
   `TimeConstrained` wrapper → leak vanished).

Root bug: `evaluate(expr_copy(X))` — evaluate BORROWS its arg and returns a fresh
tree, so the anonymous copy always leaks. `grep -rn "evaluate(expr_copy" src/`
finds ~85 latent sites. Fix idiom: `eval_and_free(expr_copy(X))` or a named copy
freed after the call. The timeout (siglongjmp) path is a deliberate, documented
exception — free the body only on the SUCCESS branch, after the timer is disarmed.

---

## Lie `bivariate` isolation ODEs must have a trivial degree-1 NullSpace (2026-09-02)

A "forward-generated" test ODE for the `bivariate` heuristic is VACUOUS if the ODE
also admits an affine (degree-1) or one-variable symmetry — `linear` / `abaco1_simple`
run first and solve it, so the pinned `DSolve`LieSymmetry` test passes without ever
exercising `bivariate`. The math-validation agent's proposed `y'=y/x+y²/x³` and
`y'=x²y/(x³+y²)` BOTH turned out to have affine symmetries (ξ=x,η=2y and ξ=2x,η=3y) —
caught by `linear`. **Before claiming an ODE isolates a higher-degree heuristic, verify
in the REPL that the lower-degree determining `NullSpace` is trivial** (build the
degree-`d−1` ansatz, `NullSpace[Outer[Coefficient, Flatten[CoefficientList[
Numerator[Together[S]],{x,y}]], coeffs]]` must be empty) AND that the one-variable
`abaco1_simple` ratios (`ω_y`, `ω_x/ω`, `ω_y/ω`) all depend on both variables. The
family `ω = y/x + A(y/x)/x` has symmetry (x², x y); choose `A` (e.g. `u²+u`, `u²−1`) so
the degree-1 system is trivial. **How to apply:** for any "heuristic N is exercised"
test, prove heuristics < N decline on that input, don't just assert the head is `Equal`.

---

## Localizing a per-call leak with no standalone reproducer (2026-09-02)

The `bivariate` FLINT-bridge leak (`tasks/flint_ratcanon_leak.md`) only reproduced
through internally-C-built expression trees — the same expression re-parsed from its
FullForm did NOT leak, so `Together[<FullForm>]`-in-a-loop was useless. Technique that
worked: (1) measure per-call growth as `definitely lost` at N=1 vs N=8 (baseline/OS
noise cancels in the delta; exactly-K×56 bytes ⇒ K nodes/call); (2) `#pragma GCC
optimize ("O0")` on the suspect `.c` files (`-O3` inlining had collapsed the true call
site into a misleading `dsolve_lie.c:196`) to get accurate stack lines; (3) **stash the
feature and re-measure on `main`** to decide introduced-vs-exposed — here the ODE
*declines* on `main` and leaks zero, proving the leak lives in the shared
integration/`Simplify` path, not the new code. **Why:** a per-call leak whose stack
points into your new file may be `-O3` inlining noise; the delta + `-O0` + stash-test
triangulation attributes it correctly. **How to apply:** don't trust a single `-O3`
leak frame; confirm with `-O0` and a stash-baseline before blaming (or editing) code.

## Solve/Reduce log/exp transcendental solving — gate & test gotchas (2026-09-03)

Made `Solve`/`Reduce` invert `Σ cᵢ Log[uᵢ(t)] == rhs` and exp equations. The exp
family already worked (the evaluator gathers `Exp[a]Exp[b]/Exp[c]→E^(a+b−c)`; a
poly/rational in `Exp[t]` goes through the `u=Exp[t]` kernel); the missing piece
was combining logs. Four traps worth remembering:

1. **`solveinv_looks_invertible` is NOT a transcendental gate.** It returns
   `true` for any `x^n` (integer `n`) because `Power[g, n]` is "peelable", so
   using it to route `Reduce` equations misrouted plain polynomials like
   `a x^2+b x+c` and dropped their leading-coefficient case split. **Fix:** gate
   on an explicit Log/Exp-head detector (`reduce_has_log_or_exp`) AND
   `Exponent[resid, var]` not a positive integer. **How to apply:** "has an
   invertible head" ≠ "is transcendental"; add a degree/head restriction.

2. **Reduce force-routes any `Log` equation to the Reals sign-diagram path**
   (`reduce_stmt_has_realfn`), so a Complexes-branch hook never sees it. The
   transcendental route had to be added as a *fallback in the reals branch*
   after `reduce_univar`/`reduce_univar_general` decline — which also preserves
   real identities like `Log[x^2]==2Log[-x]→x<0` (handled first). **How to
   apply:** for a new single-equation Reduce capability, check BOTH the
   complexes branch and the realfn-forced reals branch.

3. **Do NOT power-pull `Log[t^n]→n Log[t]` during fusion** — it is PowerExpand
   and drops solution branches. `Log[t^2]-2Log[x-t]==C1` correctly has 2
   solutions (quadratic `t^2/(x-t)^2=E^C1`); pulling the exponent would collapse
   it to 1. So the symbolic-exponent case `Log[t^n]-n Log[x-t]` is left
   unevaluated (a symbolic-degree equation with no finite closed form), which is
   *more correct* than a lossy principal-branch answer.

4. **The back-substitution corpus (`solve_corpus.m`, `SOLVE_FAIL_BASELINE=0`)
   cannot certify Root-object or `Sqrt[t²]`-branch solutions with symbolic
   parameters** — its `PossibleZeroQ→Simplify→|N|` ladder numericizes and hits
   branch cuts, so `Exp[3t]-x Exp[t]==C1` (3 `Root[]` solutions) fails there even
   though it is correct. **Fix:** keep such cases OUT of the zero-baseline corpus
   and assert them deterministically in `test_solve.c` via `Length[Solve[...]]`
   plus a lenient `AllTrue[..., PossibleZeroQ[...]&]` residual test (the top gate
   of the ladder, which does pass). **How to apply:** the corpus is for cleanly
   numericizable residuals; branch/Root-heavy correct answers need count-based
   unit tests instead.

Also: `solverad`'s rational-radical path can *hang* on some `Power`-valued
constant RHS (e.g. `Solve[Sqrt[t]/(x-Sqrt[t])==q^2,t]`); the log-radical case
`1/2 Log[t]-Log[x-Sqrt[t]]==C1` declines fast (safe) but is left as a documented
`solverad` limitation, not fixed, to avoid that fragility.

## solverad: declining is load-bearing; verify Simplify can hang (2026-09-03)

Two lessons from strengthening `src/solve/solverad.c`:

1. **`verify_candidate`'s Simplify fallback hangs on free-parameter nested-radical
   residuals.** `Solve[Sqrt[t]/(x-Sqrt[t]) == q^2, t]` hung: N[] can't numericise
   a residual with free params (q,x), so it fell to `Simplify[Sqrt[q^4 x^2/
   (1+q^2)^2]/...]`, which denests unboundedly. **Fix:** when a free parameter
   survives N[], return VERIFY_UNKNOWN (keep + Solve::nongen) WITHOUT Simplify —
   rejection is unsound on free params anyway (both squared-radical branches can
   be valid on different regimes; cf. `Solve[Sqrt[a x+c]+3x==5,x]` keeps both).
   **How to apply:** never run an unbounded Simplify to "decide" a residual that
   still has free parameters; the sound verdict is already UNKNOWN.

2. **In solverad, DECLINING is load-bearing — do not make it "try harder"
   blindly.** `Together` won't clear a `Sqrt[t]` fraction against a Power RHS
   (`E^C[1]`, `Sqrt[5]`, `2^q`), so those decline. Abstracting the opaque constant
   to a fresh symbol makes Together clear it and solves the whole class (incl.
   `1/2 Log[t]-Log[x-Sqrt[t]]==C[1]`). BUT this re-hung `dsolve_tests`:
   `DSolve`Homogeneous` inverts `1/((v-1)^(3/4)(v+1)^(1/4))==E^(...)` and RELIES on
   solverad declining it (two quarter-power radicals → degree-16 solve over a
   transcendental extension → hang) so it can fall back to an implicit/Root first
   integral. Even a degree cap didn't restore parity (DSolve then returned a Root
   whose verification was pathologically slow). **Reverted** the abstraction;
   kept only the verify fix. **How to apply:** several DSolve inversions are built
   on solverad's decline SET; widening what solverad attempts silently reroutes
   them — gate any such change and re-run `dsolve_tests` (t_homogeneous_algebraic)
   as the tripwire. Full write-up: `docs/notes/SOLVERAD_IMPROVEMENTS.md`.

## M12 — nonlinear 2nd-order Lie symmetry (`DSolve`SecondOrderSymmetry`, dsolve_lie2.c)

1. **A heuristic DSolve reduction MUST numerically back-substitute before returning.**
   `dsolve_run`'s symbolic verify treats an *undecidable* residual as acceptable
   (Solve policy — keep what can't be disproved). lie2's reductions produce solutions
   with logs/radicals whose residual `zero_test` cannot decide, so a WRONG inversion
   branch passes the symbolic verify and ships as a wrong answer. N1
   (`y²(x²y''−xy'+y)=x³`) and N2 did exactly this (residual ≈ −5, not 0). **Fix:** try
   EVERY inversion branch and reject any whose residual is numerically non-zero at
   several sample points (`l2_num_ok`). **Apply to any new heuristic/undecidable-output
   method** — the substrate verify is necessary but not sufficient there.

2. **The evaluator re-invokes a declining DSolve builtin ~3× per user call.** The
   fixed-point loop re-evaluates `DSolve[...]`; the equation re-normalizes each pass, so
   the dispatcher's own fail-memo (keyed on the equation hash) misses the repeat. An
   expensive *declining* method therefore pays its full cost ~3×. **Fix:** a
   per-top-level decline memo inside the method (hash the residual, keyed on
   `eval_toplevel_id()`), short-circuiting the repeat. A *solve* returns non-NULL so the
   expr changes and is not re-invoked — this only bites declines.

3. **TimeConstrained CAN be nested here** (empirically no crash — inner bailed, outer
   completed), and is the only reliable interrupt for a pre-existing slow sub-call. lie2
   wraps every recursive `DSolve`/`Solve`/`Integrate`/`NullSpace` in TimeConstrained
   (2–3 s) so a data-dependent slow path (e.g. `DSolve`Separable`'s explicit inversion
   hangs on the plain separable `q'==-2q(1+q)(1+2q)/r`) makes the symmetry decline
   rather than the whole DSolve spin. A wall-clock `time()` deadline (not `clock()`) is
   the outer cap. **Apply:** bound recursive sub-solves in any method that chains them.

4. **A clock()-based deadline did NOT bound the sub-evals; time() did.** Prefer
   wall-clock `time(NULL)` for a per-call CPU/hang budget in DSolve methods.

## M17 (2026-09-07): DSolve affine→Gauss ₂F₁ + normal-form pre-pass

- **`Simplify` can silently produce a WRONG rational function** when the
  denominator holds an unexpanded quadratic. Concretely
  `Simplify[9 * (3/4/(10 + (5-3 s)^2 - 7 (5-3 s)))]` returns `-3/(4 s)` where the
  true value is `3/(4 s (s-1))` — WRONG SIGN and a DROPPED POLE (at s=2 it gives
  -3/8 vs the true 3/8). `Simplify[3/(4 s (s-1))]` in isolation is correct, so the
  trigger is the unexpanded `(5-3 s)^2` in the denominator. **Lesson:** for the
  indicial-limit and change-of-variable coefficient reductions, use
  `Cancel[Together[·]]` (deterministic, correct) NOT `Simplify`. This bit both the
  pole extraction (`q0` came out `Indeterminate` from `0*Infinity`) and the mapped
  coefficient `Qt` (lost its `s=1` pole → the equation was no longer canonical Gauss
  → the affine recognizer declined). The underlying `Simplify` bug is real and
  separate; M17 routes around it. (Worth a dedicated investigation later.)
- **Route "disguised" special-function equations to the NUMERICIZING head, not the
  prettier inert one.** The associated-Legendre corpus cases were being caught by the
  Legendre row, which emitted 3-arg `LegendreP[ν,μ,x]` — correct but NON-numericizing
  for symbolic ν,μ, so both DSolve's own verify and the corpus numeric check failed
  (→ declined to series). Making the Legendre row emit only the ordinary 2-arg form
  (`μ==0`) and letting the associated case fall through to the affine→₂F₁ path (which
  emits verifiable `Hypergeometric2F1`) is what actually solved them. General pattern:
  when two forms are mathematically equivalent, PREFER the one that numericizes so the
  self-verify is genuine.
- **A "solution" that is a `SeriesData` is still `Head === List`.** A corpus/test
  check of `Head[DSolve[...]] === List` passes VACUOUSLY on the Frobenius series
  fallback. Always additionally require the closed-form head (`FreeQ[..., HypergeometricPFQ]`
  is False) or a numeric residual, else a decline-to-series reads as a win.
- **Derivative substitution needs the `y -> Function` form, not `y[x] -> body`.** A
  numeric residual check `(...y''[x]...) /. DSolve[eqn, y[x], x][[1]]` leaves `y''[x]`
  unreplaced (the rule only matches `y[x]`), so the residual never vanishes. Solve with
  the bare `y` (`DSolve[eqn, y, x]` → `{y -> Function[{x}, ...]}`) so `y''[x]`
  substitutes and differentiates.

## M17 robustness — the affine/normal-form recognizers need decline-FAST gates

- A new recognizer added to `dsolve_specialform_try` runs on EVERY 2nd-order-linear
  equation that reaches it and isn't solved earlier — i.e. mostly on the DECLINE path.
  So it must be cheap-to-decline, or it adds latency to unrelated equations and pushes
  borderline cases over the corpus's 8s `TimeConstrained` (a PASS->UNEVAL regression that
  looks like a bug but is pure latency). Gates that worked: skip the indicial
  `FactorList`/`Solve` above 80 leaves; require RATIONAL regular singular points
  (`sf_has_radical` on x1,x2 — radical RSPs make every downstream symbolic step slow);
  size-cap the normal-form potential; and a wall-clock/deadline is NOT enough when a
  SINGLE `Simplify`/`Solve`/`FactorList` call is the multi-second hang.
- **`Simplify` on radical-parametric-but-rational-in-s coefficients is a hang;
  `Cancel[Together]` is not.** The F-homotopy coefficients are rational in the mapped
  variable but carry radical exponents in several parameters; `ds_simplify` spends minutes
  canonicalising the radicals, `Cancel[Together]` does only the needed rational reduction.
- **A new method must be gated to `g_dsolve_depth <= 1` if its output can loop in a
  recursive caller.** The normal-form pre-pass emits `mu = Exp[-Int P/2] * z`; when
  `OperatorFactor` peeled a first-order factor and re-solved the order-(n-1) quotient, that
  `mu` composed back drove the evaluator into an infinite rewrite (`$IterationLimit`) on
  3rd-order cases (2.1.2-900/1199). Precedent: `dsolve_common.c:642` gates
  `dsolve_linear_normalize` the same way. The affine row (no recovery factor, no recursion)
  did NOT need this.
- **Verify a "regression" against the actual code, not just the TSV diff.** Of 11
  apparent PASS->UNEVAL regressions, several were borderline-timeout cases (e.g. 2.1.2-997)
  that ALSO time out on the pre-change HEAD binary — pure load-dependent flakiness, not
  caused by the change. Swap the changed source files for their HEAD versions and re-test
  the specific case before "fixing" it.

## M32 — §2.2.12 corpus (2026-09-09)

- **An IVP-fitter "drop unfitted branch" rule MUST distinguish an unsatisfiable branch
  from an under-determined BVP.** My first cut dropped any IVP branch that still carried a
  generated `C[k]` when `#conditions >= #constants`. That broke `y''+y==0, y[0]==0,
  y[π]==0`, whose two BCs are DEPENDENT — the correct answer `C[2] Sin[x]` legitimately
  keeps a free constant (`t_cc_bvp` regression). Fix: `dsolve_fit_constants` reports a
  per-branch `fit_state` (OK / EMPTY=scalar-Solve-returned-`{}` / UNDEF=`Undefined`), and
  `dsolve_run` decides WITH sibling context — drop UNDEF always, drop EMPTY only when a
  sibling FIT_OK exists (the wrong `±`/Root branch), keep everything else (a lone
  singularity, or a fit that fixed >=1 constant but left others = under-determined). "Fit
  progressed" (Solve non-empty) ≠ "fully fit"; never conflate leftover-constant with
  unsatisfiable.
- **Template-based antiderivative recognizers can hardcode the integration variable.**
  `risch_special.c`'s Gaussian→Erf / Ei / dilog recognizers spelled the result in a
  LITERAL `x` (`rt_template("...Erf[(rmB+rmA2*x)/...]")`), so `Integrate[E^(a^2/2), a]`
  came back `...Erf[...x...]` — silently WRONG for every non-`x` variable, and it only
  surfaced via a DSolve over indep-var `a` (1182/1190) whose solution then failed to
  verify. Thread the real variable through the template (add `"x" -> x` to the rule set;
  `ReplaceAll` does not re-traverse substitutions and the matched coefficients are free of
  `x`, so a parameter literally named `x` is safe). When auditing a numeric/Integrate head
  for a non-`x` variable, grep its output for a stray `x`.
- **`Separable` needs an implicit twin, like `Exact`/`ExactImplicit`.** It was the only
  first-order method dispatched ONLY via `dsolve_run` (explicit), so a genuinely-separable
  ODE whose `∫dy/g` is elementary-but-non-invertible (`Cot[t]y/(1+y)`) or non-elementary
  (autonomous `−2ArcTan[y]/(1+y²)`) or Root-form (cubic-in-y IVP) just declined. Adding
  `dsolve_separable_implicit_try` (via `dsolve_run_implicit`, keeping a non-elementary
  integral UNEVALUATED — `D[Integrate[f,y],y]==f` lets the implicit-function-rule verify
  still pass) closed all of them and, for IVPs, fits the constant on `G(x0,y0)` with no
  inversion.
- **`dsolve_tests` has a PRE-EXISTING 120 s whole-binary `alarm()` (`tests/test_utils.h`)**
  that `t_rischnorman_enum_cap_no_crash` (ODE A `x²−1+(y²x²+x³+x)y'==0`, a deliberately
  huge Risch-Norman basis, >200 s) exceeds on this machine — IDENTICAL on pristine `main`
  (SIGALRM → exit 14 at test #42). CI does NOT run `dsolve_tests` (only `make check-c99` +
  a Linux build), so this local-only limit went unnoticed. Corollary: when the unit suite
  "regresses", confirm against a PRISTINE rebuild before attributing it — and remember that
  running several Mathilda processes concurrently inflates every per-case timing (the 8 s
  `TimeConstrained` and the alarm both fire on wall-clock).

## M45 — §2.2.26 corpus (2026-09-14)

- **A new cascade method placed before an existing one runs on EVERY equation of its
  guard class — its DECLINE path cost is pure overhead added to cases another method
  owns, and can tip a borderline `TimeConstrained` case over.** `dsolve_ratsol2.c`
  (`DSolve`PolynomialSolution`, before Kovacic) fires on every homogeneous/forced
  2nd-order *rational-coefficient* ODE; for the common case with no polynomial fundamental
  set it must still DECLINE, but a degree-10 ansatz + a `Coefficient[·,x,j]` loop +
  `Solve` cost ~1 s, which pushed §2.2.20-1960 (`3x²y''+x(x+1)y'−(1+3x)y==0`, a ~6.8 s
  Frobenius series that ratsol2 declines) toward the 8 s `TimeConstrained` bound. Fix:
  keep the decline path cheap — a single `CoefficientList[Lnum, x]` instead of a loop of
  `Coefficient` calls, and a modest degree cap (6, not 10). Dropped 1960 to ~5.7 s. A
  too-small cap only makes the method DECLINE (never wrong), so cheapness costs nothing.
- **`CoefficientList[e, x]` works on an expression whose coefficients are funcapps
  (`a[k]`); `Exponent[e, x]` does NOT** (it returns 0 — the known funcapp bug), so an
  undetermined-coefficient search must get its coefficient equations from `CoefficientList`
  (or iterate a fixed upper bound), never from `Exponent`+`Coefficient`.
- **A stray/orphaned Mathilda process silently poisons a whole `ctest -R dsolve_corpus`
  sweep.** A hung child from an earlier REPL `TimeConstrained` probe (PID still alive) was
  competing for CPU during the sweep; because `TimeConstrained`/`alarm` are wall-clock,
  every borderline case near the 8 s bound flipped PASS→UNEVAL and 3 sections (2.2.12/15/20)
  "failed" — all passed in isolation once the stray was killed. ALWAYS `pgrep -l Mathilda`
  before trusting a corpus-sweep verdict, kill strays, and re-run clean. (Reinforces the
  no-background-pollers / warm-vs-cold lessons; user time can also inflate under contention
  in the threaded `-DMATHILDA_THREADS` build.)
- **`Bernoulli` leaked its internal reduction symbol `DSolve`Y` into the answer when the
  integrating-factor integral was non-elementary.** The linearised coefficients A, B are
  Y-free mathematically but stored TEXTUALLY carrying the undistributed `Q = FY − Y F_Y`;
  `Cancel` each before the linear solve (never `Simplify` — hangs on radicals). A non-
  elementary integrating factor is exactly the case where the frozen symbol survives, since
  the elementary case collapses it away during evaluation.
- **A "zero-IC → y≡0" IVP shortcut is UNSOUND without a homogeneity check — it shipped wrong
  answers across 15 sections (M47/§2.2.28).** The intended win: a homogeneous linear IVP with
  the complete zero derivative-ladder `y^(k)(x0)==0`, k=0..n−1, at one point has the unique
  solution `y≡0` (nonsingular Wronskian ⇒ C=0), which closes an IVP whose fundamental set is a
  `Root[]` object (irreducible characteristic poly, §2.2.28-2713) where `Solve` bubbles on the
  Root-coefficient fit. The FIRST guard (one condition per constant, all values literal 0, one
  point, order set {0..n−1}) looked airtight but MISSED that the body may be NONHOMOGENEOUS:
  for `y''+y==t, y(0)=0, y'(0)=0` the general body is `t + C[1]Cos + C[2]Sin`, so zeroing the
  constants leaves the particular `t` — which satisfies the ODE and `y(0)=0` but VIOLATES
  `y'(0)=0` → verdict FAIL (a demonstrably-wrong answer). It broke every IVP-heavy section
  (§2.2.1/4/6/8… first-order, which can't even reach higher-order VoP — the tell that it was
  the fit path, not the VoP change). Fix: fire the shortcut only when the body with all
  constants set to 0 is STRUCTURALLY 0 (`ds_is_structural_zero(body[C->0])`) — the exact
  homogeneity test; a nonhomogeneous body ≠ 0 falls through to the ordinary fit. Meta-lesson:
  a "shortcut answer" derived from an IC pattern must be checked against the BODY, not just the
  conditions — and the full `ctest -R dsolve_corpus` regression (which found this) is
  non-negotiable before landing a change to a SHARED path like `dsolve_fit_constants` (every
  IVP) or `dsolve_variation_of_parameters` (every nonhomogeneous solve), even when the section
  under test is green.

## M48 (§2.2.29): three converter transcription bugs — always spot-audit a fresh corpus, and verify byte-identity by OLD-vs-NEW converter on the SAME HTML (not re-fetch)

**Context.** §2.2.29 needed **no DSolve solver change** (the first-order + linear-system stack
already solves it), but a spot-audit of the *generated* corpus caught three distinct converter
(`tools/latex_ode_to_mathilda.py`) transcription bugs — each of which silently produces a WRONG
equation that parses fine and would score a bogus verdict:
1. **`\sqrt` letter-glue**: `x-k\sqrt{x²+y²}` → `kSqrt[...]` (a bogus single symbol, not `k·Sqrt`),
   because `\sqrt` is protected before the letter-split and isn't a FUNCS head. Fix: split a
   *letter* (not digit — `2\sqrt{x}`==`2*Sqrt[x]` is already correct and must stay byte-identical)
   before `\sqrt`. This is the same class as prior latent bugs 2.2.24-2360 / 2.2.26-2536 — a single
   general fix corrected all three.
2. **`\textit{x\_}N` italic-glued subscript** (2824): source rendered `x_{1}` as `\textit{x\_}1`
   (index *outside* the brace), which defeated subscript+prime handling → `^{\prime}` became a
   literal `^(prime)` power and the function list defaulted to `{y}`. Distinct from §2.2.28's
   `\textit{f\_1}` (index *inside*).
3. **System variable `h` vs arbitrary function** (2806/2807): `h∈ARBFUN={f,g,h}` was ALWAYS dropped
   from the function list, but here `h` is a genuine 4th system variable (`x,y,z,h`). The correct
   discriminator is *start-anchored*: a symbol that HEADS its own derivative row (`h^{\prime}&=…`)
   is a dependent variable; an `f'(x)` embedded in a scalar ODE's body (§2.1.2 Abel/Riccati) stays
   arbitrary. A substring/`re.search` match would wrongly promote §2.1.2's embedded `f'`.

**Why:** a converter bug is a *silent wrong-equation* — it parses, so the harness dutifully scores
it (2360/2536 were even false-PASS on the garbled `tSqrt` head, as formal implicit solutions). The
only defense is a spot-audit of the generated `.m` on every new section (function-list vs
derivative-count checker; grep for letter-glued function heads `[a-z](Sqrt|Sin|…)[`).

**How to apply.**
- On EVERY new corpus section, before measuring: (a) run a system function-list vs derivative-count
  consistency check; (b) grep for letter-glued function heads and mangled derivative notation
  (`^(prime)`, `x_1`, glued `[a-z]Sqrt[`); (c) spot-read ~10 records against the source `alttext`.
- **Byte-identity verification for a shared converter change is best done as OLD-converter vs
  NEW-converter on the SAME fetched HTML**, not "re-fetch prior section and diff vs committed": the
  12000.org `current_version` site drifts and old tex4ht URLs are now redirect stubs, so a re-fetch
  diff conflates site drift with your change. `git show HEAD:tools/latex_ode_to_mathilda.py` → run
  both on the identical HTML → diff isolates exactly your change's effect. For a section you can't
  re-fetch (§2.1.2 stub), test the risky function (`detect_symbols`) directly old-vs-new on
  representative reconstructed inputs.
- A general converter fix legitimately corrects *latent* wrong records in prior sections; when it
  does, regenerate those sections, confirm the diff is EXACTLY the intended correction, and re-check
  their gate baselines (2360/2536 stayed PASS → baselines unchanged).

---

## M49 (§2.2.30) — Greek-letter variables in the converter + inverse-hyperbolic integrating factor

Two general fixes; both examples of the same discipline: a spot-audit caught a *silent
wrong-equation* the harness would have dutifully scored, and a hang-to-UNEVAL was a fixable
solver defect, not a genuine no-closed-form gap.

**1. Greek-letter macro must be a first-class variable in the converter.** The whole
symbol-detection layer of `latex_ode_to_mathilda.py` assumed single-letter (`[A-Za-z]`) variable
names, so `θ` (`\theta`, kept in backslash form through `_implicit_mult` as a protected macro and
canonicalised late) was invisible as a variable:
- 2972/2973/2992 are `dr/dθ` ODEs — θ the INDEPENDENT variable — mis-read with indvar `x` and θ as
  a constant (a solvable but WRONG equation, a false-PASS risk).
- 2984 is `sin(θ)·θ'(t)+…=0` — θ the DEPENDENT function of `t` — whose derivative `\theta^{\prime}`
  mangled to a literal `^(prime)` power, function list defaulting to a fallback letter.
The fix has four coordinated parts (all strict no-ops unless a Greek letter is actually a variable):
(a) primed-symbol detection recognises a Greek macro as a dependent variable (`NAME_RE` alternation
+ `_canon_sym`); (b) a lone present Greek letter is adopted as the independent variable **only for a
first-order ODE** — THE ESSENTIAL GATE: without it, a 2nd-order autonomous eigenvalue problem
`y''+λy=0` (§2.2.29-2834ff, `_missing_x`) wrongly promotes the eigenvalue `λ` to the indvar (this
regression was caught by the byte-identity sweep, NOT by reasoning — see below); (c) `convert_side`
canonicalises Greek *variable* macros to ASCII before the mains/derivative pass (the general GREEK
sub at the end runs too late for the derivative pass to see them); (d) the placeholder-expansion
regex must accept multi-character identifiers (`[A-Za-z][A-Za-z0-9]*`, not `[A-Za-z][0-9]*`), or the
multi-char `theta` placeholder survives unexpanded as `theta 0` / `theta 1`.

**The byte-identity sweep is not optional and it earns its keep.** My first cut of (b) adopted ANY
lone present Greek letter as indvar; the OLD-vs-NEW-converter-on-same-HTML diff of §2.2.29
immediately flagged 2834–2839 flipping `y''[x]+lam y[x]==0, y, x` → `y''[lam]+lam y[lam]==0, y, lam`.
The OLD converter was "correct" there only because it was BLIND to Greek letters; my fix exposed a
latent over-eagerness (the same single-non-main-letter rule already has this shape for Latin
letters). The first-order gate is the fix. Lesson: when generalising a detection heuristic, run the
full OLD-vs-NEW sweep across every regenerable prior section — reasoning about "it's a no-op" is not
proof; the diff is.

**2. A hang-to-UNEVAL in a LINEAR ODE is a fixable defect, not a gap.** 2980 `(x²−1)y'+4y=−(x²−1)²`
is linear, `sympy=True`, yet UNEVAL. Isolation (each integrating-factor piece computed separately)
showed the integrals are all fast; the hang was `Integrate[μ q]` with `μ=Exp[−4 ArcTanh[x]]` left
un-rationalised. `dsolve_linear_factor_solve` already did `PowerExpand[Simplify[μ]]` (tuned for the
trig `Tan→Sec` case), but `Simplify` alone does NOT collapse `Exp[c ArcTanh[x]]` — it needs
`TrigToExp` to rewrite the inverse hyperbolics to Logs first, after which `Simplify` gives the real
algebraic `(x−1)^a(x+1)^b`. Fix gated to `ArcTanh`/`ArcCoth` present and `ArcTan`/`ArcSin`/`ArcCos`
absent (those rationalise to COMPLEX powers `(1−Ix)^I` — not simpler, and could derail a working
ArcTan-IF case). Empirically validated the transform on 8 representative μ (trig, polynomial,
inverse) BEFORE touching C — only case 1 (ArcTanh) changed, everything else byte-identical — and
simulated the full linear solve in the REPL (general + IVP both residual 0) before the C edit.
`ds_contains` uses exact interned-pointer matching, so `ArcTanh` ≠ `ArcTan` (no substring hazard).

---

## ParallelMixedTower: `Sqrt[Tan[x]]` failed on a nested-`Function` closure gap (2026-09-21, v0.164)

`Integrate[Sqrt[Tan[x]], x, Method -> "ParallelMixedTower"]` returned unevaluated
while the SymPy reference (`mixed/parallel_mixed.py`) and Mathematica solved it.
The port (`src/internal/mixed/ParallelMixed.m`) HAD the SplitSpecials feature the
case needs; it was silently disabled.

**Root cause.** `splittable` (the gate that lets a degree-≥2 special be split into
linear factors over the algebraic closure) was computed by a pure function nested
inside another: `AnyTrue[unkLogs, Function[pl, AnyTrue[gens, …pl[[1]]…#…&]]]`.
**Mathilda's `Function` does not close over an enclosing `Function`'s parameter**
(known: [[project_mathilda_function_no_closure]]) — the inner body saw a free `pl`,
so `PolynomialQ[pl[[1]], #]` was `PolynomialQ[Part[pl,1], #]` → `False`, and
`splittable` collapsed to `False`. With no split, `iPIM` reported a
holomorphic-remainder "not elementary" certificate that pre-empted the outer split
retry.

**Fix (root cause, v0.164).** First diagnosed as a `.m`-level issue and patched with a
`With[]` injection; then the user asked to fix the underlying inconsistency with
Mathematica, so the real fix landed in the **evaluator**: `substitute_names`
(`src/purefunc.c`) now descends into nested `Function` expressions, dropping only the
names a nested `Function` actually rebinds. The `.m` `With[]` band-aid was reverted —
the natural nested-`Function` form now works. The rule is asymmetric and that
asymmetry was the original blind spot: a **named** param is shadowed only by a nested
`Function` rebinding that name; a **slot** `#` is claimed by the innermost enclosing
`Function` of any form (so `substitute_slots` still does NOT descend). Covered by
`test_purefunc.c::test_purefunc_closure` (partial application, named-in-named,
shadowing, multi-param partial shadow, deep nesting, slot shielding).

**Debugging path that worked.** Verbose trace (`"Verbose" -> True`) showed only ONE
special log `log(1+u^4)` even under forced `"SplitSpecials" -> True` — i.e. the split
never ran → `splittable` False. Probing the exact expression standalone gave `True`;
the difference was `pl[[1]]` (an OUTER Function param) referenced inside an INNER pure
function. Probe C nailed it: `Function[pl, Map[(pl[[1]]+#)&, {10,20}]][{5,9}]` →
`{10+Part[pl,1], 20+Part[pl,1]}` — `pl` literally free.

**Lessons.**
1. A Mathilda↔Mathematica *semantic* discrepancy in a core construct (here
   `Function` closures) should be fixed in the **evaluator**, not worked around per
   call site. The `.m` `With[]` band-aid would have masked the bug and left it latent
   across the whole 2500-line port (and everywhere else Function nests); one
   `substitute_names` change fixes all of them and is verifiable against Mathematica
   directly (`Function[x,(x+#)&][10]` → `(10+#)&`, etc.). Prefer the root cause.
2. A false "not elementary" is a *fixable defect*, not a coverage gap — the same
   trap as the DSolve linear-ODE hang above. The feature was present; a Mathilda
   idiom silently disabled it.
3. Verify a branch-sensitive Root-object antiderivative **numerically** (residual
   ~1e-24 at several points), not by symbolic `Simplify` (>300s over the Root
   objects) — and assert the head too, since `D[]` of an unevaluated `Integrate`
   returns the integrand and passes a residual test vacuously.

## 2026-09-22 — Mathematica divergence fixes (A1–A10) + FLINT nmod_poly

1. **A print-formatting change has a very broad test blast radius.** The B2
   denominator fold (`1/4/Sqrt[2]` → `1/(4 Sqrt[2])`, correct, matches MMA)
   turned ~10 suites red because the OLD form was baked into their expected
   output (parfrac, radicals, integration corpora). Run the FULL suite (or at
   least every print-touching suite) BEFORE committing/pushing any change to the
   printer. I pushed v0.170 before the backstop finished and had to revert B2
   (v0.171). Classify each broad-suite failure against a baseline build of the
   parent commit (git worktree add /tmp/x <parent>) before assuming it's yours.
2. **Distinguish pre-existing/flaky failures from regressions with the baseline
   binary, not reasoning alone.** MoebiusMu[10^50+1] flaked (1 vs -1) via ECM
   non-determinism; PrimeNu, qrdecomposition (segfault), and two integrator
   representation/decline cases failed identically on f9670b19 — all pre-existing.
3. **A2 and A6 shared one root cause**: PolynomialMod not reducing Rational
   coefficients also defeated PolynomialExtendedGCD's modular Euclidean loop.
   Fix the reducer once, both fall out.
4. **The packed/NDArray transparency gate does not protect Hold* iterator specs**
   (Do/Table/Sum/Product) or AWARE heads — a packed list reaches them
   un-materialised; materialise in iter_spec_parse (one fix point).

## 2026-09-25 — Profile the .m PHASE before building a C kernel (Charlwood mean-time)

Chased the ParallelMixedTower mean-time tail. `sample` C-self-time (collect_symbols_in on
A28; evaluate_step churn on A1/A2/A3) read like "tower coefficient arithmetic → build a native
CRE." Built a validated `fmpz_mpoly_q` handle kernel (TowerCRE). Then temporary `.m`-phase
`AbsoluteTiming` timers showed the tower pair ops (Padd/Pmul/Pdiv) are ~0.005 s — a NON-bottleneck.
Real per-case costs: A28 = `VanishOrder` sqrt-series at Root places; A1 = AnsatzSystem
`ans_build`/`ans_eqn` (Expand/CoefficientRules over Q); A27 = entirely upstream (BuildTower/
splitspecials). Rule: after `sample`, add in-process `.m`-phase region timers (a HoldRest `PMtick`
accumulator) and run the real case ONCE before choosing a C target. Also verify an "obvious" opt
actually helps: "expand the series once to order N" was SLOWER (the vanish-order loop stops at the
first nonzero coefficient). See harness memory `feedback_profile_dotm_phase_before_c_kernel`.

---

## Reordering a method cascade exposes latent grind in stages it used to short-circuit (2026-09-25, v0.191)

**Context:** moving `Integrate`GoursatAlgebraic` from an early cascade position to the end (after
`ParallelMixedTower`) was requested as a one-line reorder. It was correct (tests pass) but the
pseudo-elliptic `F/R^p` integrands Goursat used to catch first now flowed into the general *search*
stages, which grind for tens of seconds before declining — an effective hang for `Integrate[(t-1)/
((t+2)Sqrt[t^3-1]), t]`.

**Lesson — when you move a specialist stage later in a polyalgorithm cascade, the inputs it used to
consume become new inputs to whatever now runs before it.** Any stage that is *slow to decline* on
that input class was previously masked and will now surface as a regression. A cascade reorder is a
correctness-neutral but performance-significant change; always measure the moved-past inputs.

**How to apply:**
- Bisect a cascade grind with per-stage `clock()` markers guarded to the OUTERMOST call
  (`g_integrate_depth == 1`) — recursion otherwise pollutes per-stage wall time and misattributes the
  sink. Use `ulimit -t` per-process so one hang doesn't block the other probes; run each candidate
  integrand/method in its own process.
- The fix pattern: a single cheap *structural* predicate (here `has_pseudoelliptic_radical`: a
  `Power[base, Rational]` whose `base` is a degree-≥3 polynomial via `Exponent`) that gates the
  grind-prone SEARCH stages off for exactly the moved-past class, letting the intact input reach the
  specialist. Do NOT gate the cheap deterministic pass of a stage — `DerivativeDivides` has a
  direct-quotient-only entry (`integrate_derivdivides_try`) that still catches genuine folds; route to
  that instead of disabling the whole stage.
- Gate the CASCADE call site, not the shared routine, when the explicit `Method -> "..."` surface must
  keep the full (grinding-but-sometimes-succeeding) search.

See harness memory `[[feedback_integrate_cascade_ordering]]` and `[[project_integrate_parallelmixedtower]]`.

---

## Refine implementation (v0.197) — string-rule synthesis + assumption-engine gotchas

Building `Refine` on top of the shared assumption engine (`apply_assumption_rules`,
`prov_*`, `element_decide`) surfaced three reusable traps. All were self-caught via
smoke tests + valgrind; recording so they don't recur when adding assumption rules
or new symbolic builtins.

1. **Rule RHS uses the BARE pattern name, never `name_`.** In the string-rule
   synthesis (`simp_assume_rewrite.c`) the LHS binds `p_`, `base_`, `c_`, but the
   RHS must reference them as `p`, `base`, `c`. Writing `Power[base_, %s c_]` on the
   RHS builds `Pattern[base, Blank[]]`; the binding substitution then rewrites the
   inner name (`base -> a`) giving `Pattern[a, Blank[]]` = `a_`, which leaks a
   pattern variable into the result (`(a b)^p_`, `a_^(b c_)`). The existing rules
   already show the convention (`... :> Power[x, 2 r]`, bare `r`). Mirror them.

2. **A "collect the free variables" walk must NOT recurse into function heads.**
   A recursive symbol collector that descends into `e->data.function.head` picks up
   `Plus`, `Times`, `Complex`, `Re`, ... as if they were variables. This silently
   broke the "all free symbols are real -> ComplexExpand" gate: `Re[a]` (bare-symbol
   arg) worked, `Re[a + b I]` did not, because `prov_re("Times")` is false. Descend
   into arguments only (see `collect_bare_vars` in `refine.c`).

3. **`evaluate()` borrows its argument** (internal copy, never frees) — so
   `evaluate(expr_new_function(...))` leaks the freshly-built wrapper. Use
   `eval_and_free(...)` for anything you construct on the spot, or free it after.
   valgrind pinned this to `parse_expression`/`ComplexExpand`/`Reduce` wrappers;
   the fix made Refine's `definitely lost` identical to the Simplify baseline. See
   `[[project_evaluate_borrows_argument]]`.

Architecture note: capability gaps for Refine were closed in the SHARED engine
(`prov_re`/`prov_int` special-function + inequality⟹real rules; the structural
post-pass for Floor/Ceiling/Mod/Re/ArcTan), so `Simplify` inherits them. Only the
Reduce/CAD-backed positivity *wiring* (deep-positivity pass, predicate entailment)
is Refine-local, deliberately kept off the hot `prov_pos` path. Reduce/CAD has no
cooperative abort, so `TimeConstraint` is checked between entailment calls only
(best-effort), never via async `TimeConstrained` (malloc-lock crash risk). See
harness memory `[[project_refine_string_rule_rhs_bare_name]]`.
## Refpages are part of "documented" (2026-09-24)
- Mistake: shipped ~120 graph heads with docstrings and grouped H3 spec prose, and called them documented. None had a refpage.
- Rule: a builtin is documented only when `docs/spec/builtins/<cat>.md` has an H2 naming it (`## Name` or `## A / B`) with usage bullets, **Features** and fenced ```mathematica `In[n]:=`/`Out[n]=` examples. That is the only structure `site/generate.py` mines. Then run `make docs` and commit `site/docs`.
- Check: `python3 -c "import sys; sys.path.insert(0,'site'); import generate as g; f=g.discover_builtins(); c,s=g.parse_spec_files(); print([n for n in f if n not in s])"` lists the builtins that have no section.

## Refine stress test: soundness bug + methodology self-checks (2026-09-26, v0.203)
- **Soundness lever found by an adversarial corpus, not by feature probes.** A 159-case
  first-principles corpus (SameQ-based, per-case process isolation) exposed that the
  assumption-aware zero test (`decide_schwartz_zippel_core`) samples each symbol
  independently and so IGNORES coupling-equality facts (`a==b`, `a-b==0`), returning a WRONG
  `False` — poisoning both `Refine` and `PossibleZeroQ`. Root-cause fix belonged in the shared
  zero test (downgrade FALSE→UNKNOWN when an unenforceable fact touches e's symbols), not a
  Refine-local band-aid. Rule: for a soundness bug in shared machinery, fix the source; audit the
  blast radius (ran refine/simplify/pzq/element/assuming suites) before trusting it.
- **Distinguish equality vs inequality when trusting a sampler FALSE.** Equalities restrict to a
  lower-dimensional variety (identically-zero changes there → FALSE unsound). Inequalities carve a
  full-measure region (identically-zero unchanged → FALSE sound). Over-downgrading inequalities
  regressed `Refine[a==b, a>b]→False`. Get the dimension distinction right.
- **The verdict harness caught my OWN wrong expected values.** Two "gaps" were my errors: I wrote
  expected forms assuming a symbol was real when the assumptions didn't establish it
  (`Refine[Sqrt[x^2 y^2], Assumptions->y<0]` keeps `Sqrt[x^2]`; `Refine[Sign[x^2+1]]` with no
  assumption stays — x could be complex). First-principles derivation means re-deriving under the
  EXACT assumptions given, not the intuitive ones.
- **Accumulator/data-symbol collision (again).** `r = Refine[(x^2)^r, ...]` self-referenced into
  the recursion limit (false HANG). Batch harnesses must use an accumulator name that cannot appear
  in any test expression. See `[[feedback_benchmark_accumulator_variable_name_collision]]`.
- **Elegant robustness fix beats raising a cap.** The 16-symbol rule-buffer overflow (which dropped
  ALL rules) was fixed by pruning rule synthesis to symbols actually in the target expression — kills
  the O(n²) pairwise blowup and is a general speedup — rather than enlarging `MAX_SYM`/the buffer.

## A `Together` that fixes one shape can be the expensive step on another (M61, 2026-09-30)

`dsolve_verify_parametric` substituted an **uncancelled** `dY/dX` into a residual that raises
it to a power (`x y'³ == y y' + 1` cubes it), and `zero_test`'s canonicalisation of the
degree-exploded rational never returned — a >120 s hang reachable from every parametric answer.
`Together` on the quotient before substitution collapses it to `t` in 0.05 s. The fix was real
and the reasoning for it was right.

**But ungated it was itself a regression.** On a parametric candidate carrying radicals —
2.1.2-980's `(x²+y²)^(3/2)` — `Together` is the slow step: 6 s → **51 s**, plus a
`$RecursionLimit` blowup, and it also pushed 2.1.2-702 from 8 s to 56 s. Nothing in the
section corpus or the fifteen unit/stress suites caught it; only the **full §2.1.2 master run**
did, via 3 SIGILL crashes and a non-PASS count 3 over baseline. The fix is
`if (ds_is_rational_in(yprime, tname))` — apply the cancellation exactly where it pays.

Two rules out of this:

- **A normalisation is not free.** `Together`/`Simplify`/`Expand` inserted to make one class
  cheap must be gated to the class it helps, because the generic path will meet inputs where the
  normaliser is the dominant cost. This repo already has the pattern in several places
  (`ds_has_fractional_power` guards, `nh_norm`'s placement) — follow it by default.
- **Run the master corpus before claiming a latency fix is free.** A cheap per-case probe and
  the curated suites both said the change was pure gain. The 1204-case run is the only thing
  that samples enough shapes to find the counter-case. See
  `[[feedback_dsolve_corpus_regression_check_isolated_ab]]`.

## An "assert it rather than assume it" check rejected the IDEAL case (M61, 2026-09-30)

The inert-VoP gate splits the residual by its inert integrals and checks each coefficient. I
asserted `Exponent[resid, Z_i] == 1` — "degree 1 is guaranteed by the construction, so assert it
so a future consumer fails loudly". Three of the four target cases then failed the gate, and the
reason was the opposite of a defect: the coefficient `L[basis_i]` had **cancelled exactly**, so
`Z_i` did not appear at all and `Exponent` returned 0. Degree 0 is the *best* outcome — the piece
is verified symbolically and needs no sampling.

The lesson is not "don't assert"; it is that an assertion on a *derived* quantity must enumerate
every value the derivation can legitimately produce, including the degenerate-because-perfect
one. Writing the check as `absent → continue; linear → sample; higher → reject` is both stricter
(a degree ≥ 2 still fails loudly) and correct.

## Never `git checkout-index` on a tree a concurrent session is using (M61, 2026-09-30)

To commit only my own hunk of a changelog a peer session was also editing, I staged my hunk
with `git apply --cached`, then reached for `git checkout-index -f <file>` to re-sync the working
tree — which writes the INDEX over the working tree and **silently destroyed the peer's 55
unstaged lines**. It was recoverable only because I still had `git diff > patch` from before.

The safe primitives for this job, on a shared tree:

- stage a subset: `git diff -- <file> > p; <filter hunks>; git apply --cached p`
- undo a working-tree hunk: `git apply -R <that-hunk>.patch` — never `checkout`,
  `checkout-index`, `restore`, `reset --hard`, or `stash`, all of which discard by file, not by
  hunk, and take the other session's work with them.
- and **save `git diff` of any shared file before touching the index**, so a mistake is a
  re-apply rather than a loss.

Reinforces `[[feedback_shared_tree_no_destructive_git]]` and
`[[feedback_shared_tree_concurrent_session_files]]`: the rule is not just "don't reset" — it is
that any command whose unit of work is the *file* is destructive when someone else owns part of
that file.

---

## A new cascade stage is charged to every input the cascade FAILS to close (v0.240)

Self-caught, one commit late. `Integrate`ParallelMixedSpecial` (v0.239) was added
as the last stage of the Automatic cascade **without a wall-clock budget**, while
the stage immediately before it has carried one since v0.161 with the reason in
its own comment: *interactive `Integrate` has no timeout of its own.*

The asymmetry is the whole lesson. A cascade stage's cost is not paid by the
integrands it closes — those are the fast ones, measured here at 0.019–0.187 s.
It is paid by every integrand that reaches it and it cannot close, because
"cannot close" for a search that escalates through six configurations means
*running all six to exhaustion*. So the number that matters when adding a stage
is its **worst case on input it will decline**, and the place to look for that
number is the last stage before yours, which has already met the problem.

Concretely: `Integrate[Sin[x^2 + Log[x]] Cos[x], x]` 47.6 s → 97.3 s, and
`integrate_newton_leibniz_tests` 50.5 s (rc 0) → 120.06 s / SIGALRM.

Three things I would do differently, in order of value:

1. **When adding a stage to a cascade, port its neighbour's guard rails, not just
   its call shape.** I mirrored `try_parallelmixedtower`'s structure faithfully —
   the `tc_async_defer` region, the message mute, the decline predicate — and
   missed the budget, which is not in `integrate.c` at all but in the `.m` the
   neighbour calls. Copying the C wrapper is not copying the contract.
2. **Time the stage on input it CANNOT close, before wiring it into Automatic.**
   Every verification I ran was on cases it closes or honestly declines *fast*;
   the corpus harness drives the worker directly and so never exercised the
   cascade at all. A "declines correctly" test says nothing about how long the
   decline takes.
3. **Read a suite's runtime, not just its exit code.** `newton_leibniz` was at
   50.5 s of a 120 s alarm *before* this work — ~47 s of it one pre-existing
   case — so it had no headroom to lend. A suite sitting at 40 % of its alarm is
   a standing constraint on every cascade change, and nothing surfaces that but
   looking.

Related, and the reason this class keeps recurring: `[[project_cascade_reorder_exposes_latent_grind]]`
(reordering exposed a latent grind) and the v0.237 note at line 3937 above (a
normaliser inserted to make one class cheap becomes the dominant cost on
another). Same shape each time — **a change that helps a class you chose is
charged to a class you did not.**

## A guard added beside the root-cause fix outlives the defect, and only a reachability argument retires it (v0.241)

`ParallelMixed.m` gated the Proposition 9.2(b) non-elementarity certificate on
`q =!= None` — the tower carrying an algebraic curve — for 73 versions, and the
comment justified it mathematically: *"the holomorphic-remainder (second-kind)
certificate presupposes an algebraic curve of positive genus."* That justification
was invented after the fact. `git log -S` on the guard found it landing in commit
5440fb16 **in the same commit as the real fix**, and the commit message says so
plainly: a ragged `Transpose[{pts, taus}]` in `RealisePoints` was left unevaluated,
so unequal residues were never realised and two ELEMENTARY integrands reached an
inconsistent system and were certified non-elementary. `Transpose -> Thread` fixed
that; the guard was belt-and-braces over a bug that no longer existed.

Cost of the leftover: **48 corpus cases**, 247 -> 295 of 312.

Three things worth keeping:

1. **Read the commit that introduced a guard before trusting the comment on it.**
   The comment stated a theorem; the commit stated a bug. When the two disagree, the
   commit is the evidence and the comment is the story someone told afterwards. One
   `git log -S '<the guard expression>'` was the whole investigation.
2. **Retire a guard by REACHABILITY, not by re-arguing the theorem.** The soundness
   question "is Proposition 9.2(b) valid without a curve?" is hard and I could have
   argued it either way. The question that actually settled it is cheap and
   decidable: the guarded branch is entered *only when the ansatz system is
   inconsistent*, the two integrands that motivated the guard now SOLVE, so the
   branch is unreachable for them whatever the guard says. I then probed fifteen
   more elementary curve-free integrands chosen to stress the logand set — fourteen
   solved, the fifteenth certified correctly through a different path. The
   regression test asserts SOLVES, not "does not certify", because a solution
   *proves* the branch was never reached; "does not certify" would pass vacuously
   the day the stage starts declining for an unrelated reason.
3. **A subagent review that contradicts you is worth more than one that agrees, and
   is still not evidence.** The review I commissioned said the deletion was unsafe
   and named `Sqrt[Tan[x]]` as a live false certificate. It was right that the case
   reaches `sol === {}` with all bounds proved, and wrong that the surface breaks —
   the retry ladder splits `1 + u^4` and the case solves. But chasing its claim is
   what found the *real* bug, which was somewhere else entirely (below). Verify the
   claim, keep the lead.

**The real bug it led to.** `Options[ParallelIntegrateMixed]` defaulted
`"StructureTheorem" -> False`, so `BuildTower` would raise towers with
algebraically DEPENDENT generators — `E^x` beside `E^(2x)`, `Log[x]` beside
`Log[x^2]` — over which every residue argument is vacuous. Four elementary
integrands were certified non-elementary through the *residue* path, entirely
independently of the guard I was removing. `Exp[2x]/(1 + Exp[x])` is
`E^x - Log[1 + E^x]`; Mathilda called it non-elementary. Pre-existing since the
port, and invisible because the special stage always passed `True` explicitly.

**How I knew it was pre-existing, rather than assumed it.** The payload shape
argued it (my branch throws a String in slot 2; these carried an expression), but
an argument is not a measurement. `git worktree add --detach` on pristine `HEAD` —
additive, and safe on a tree a concurrent session is using, unlike `git stash` —
plus a copy of the binary, reproduced all four identically. That is the standing
technique: `[[feedback_dsolve_corpus_regression_check_isolated_ab]]`.

**And the check I nearly skipped.** The fix moved `ArcTan[x]/Sqrt[1 + x^2]` from
"declined" to "certified non-elementary", and I was about to accept it because it
felt non-elementary. Instead: `x = Sinh[u]` (substitution checked numerically to
15 digits) reduces it to `Integral[u/(E^u +- I)]`, and Mathilda independently
closes that family with `PolyLog[2, .]`. Genuinely non-elementary. `SymPy` returning
an unevaluated `Integral` proved nothing and I did not count it —
`[[feedback_verify_reference_values_never_recall_them]]` applies to elementarity
just as much as to constants.

A user-visible tail nobody asks for until it ships: releasing ~50 withheld answers
made them reach plain `Integrate`, where they arrived as raw Weierstrass rationals
(`CosIntegral[x] - Log[x]/(1 + Tan[x/2]^2) + ...`) behind an `Integrate::nonelem`
warning emitted by an earlier stage that no longer had the last word. Both had to
be fixed in the same commit. **Unblocking an answer is not done when the answer is
correct; it is done when the answer is one a user would want to read.**

## The zero test is where a symbolic engine's wrong answers come from (v0.242, and the rest of the session)

`Can` is Part II's zero test: every entry of every ansatz system, every conjunct of
the non-elementarity certificate and `VerifySource` all decide through it. Its fast
path — map the algebraic constants into a number field, `Together`, `Cancel`, map
back — returned a **false NON-zero** on a shape `Together` declines to touch, while
the slower path it was built to avoid got those same inputs right.

Everything downstream inherited that, and the symptoms looked like four unrelated
problems:

- a **false certificate** on an elementary integrand (the remainder of `Sin[x]/x^2`,
  whose antiderivative is `-Sin[x]/x`, certified non-elementary);
- three corpus cases filed as *missing coverage* (`sin(x)/x^2`, `sin(3x)/x^2`, and
  half of `sin(x^2)`), which were nothing of the kind;
- both remaining `WEAK` partial-mode cases;
- `VerifySource` rejecting a correct exponential source.

One guard fixed all four. **When several "unrelated" gaps cluster in one subsystem,
suspect the predicate they all consult before suspecting the algorithms.**

Four transferable things.

1. **A fast path is only entitled to the cases it actually handles.** The detour
   exists because the direct path is ~27× slower on `Complex` atoms. That justifies
   *trying* it; it does not justify *trusting* it. `Can` now checks its own work — a
   `Together` that succeeded leaves no negative power in the numerator — and falls
   back when it did not. Cheap, local, and it converts a wrong answer into a slow
   one.

2. **My corpus could not see the bug, and I nearly concluded from that that there
   wasn't one.** 312 cases and 114 more, zero false certificates — because both
   judge the *final* answer of the stage, and the false certificate was on an
   *internal* sub-integrand of a case that was already declining for another reason.
   A green corpus bounds the failures it is shaped to see. I found this only by
   tracing a case I was trying to *improve*, not by auditing.

3. **A guard added for one bug outlives it, and the way to retire it is a
   REACHABILITY argument, not a re-derivation.** The `q =!= None` gate on the
   certificate had stood 73 versions behind a comment stating a theorem; `git log -S`
   found it landing in the same commit as the real fix, and the commit message said
   so. What retired it was not re-arguing Proposition 9.2(b) but showing the guarded
   branch is entered only when the ansatz system is inconsistent, and the two
   integrands that motivated it now *solve*. The regression test therefore asserts
   they SOLVE — strictly stronger than "do not certify", which would pass vacuously
   the day the stage starts declining for an unrelated reason.

4. **Unblocking an answer is not done when the answer is correct.** Releasing ~50
   withheld answers put them in front of users for the first time, where they arrived
   as raw Weierstrass rationals in `Tan[x/2]` behind an `Integrate::nonelem` warning
   emitted by an earlier stage that no longer had the last word. Neither was visible
   to the corpus judge, which asks only for a verified answer carrying the right
   head. Both had to ship in the same commit as the unblocking.

And one on method: a review agent I commissioned **disagreed with me**, called the
change unsafe, and named a case (`Sqrt[Tan[x]]`) that turned out to be fine. Chasing
its claim is what found the genuinely bad bug — `StructureTheorem` defaulting to
False, so Part II built towers with algebraically dependent generators and had been
emitting four false certificates on elementary integrands since the port. I verified
that was pre-existing with `git worktree add --detach` on a pristine HEAD rather than
arguing it from the payload shape, per
`[[feedback_dsolve_corpus_regression_check_isolated_ab]]`. **Verify the claim; keep
the lead.**

Related: `[[feedback_verify_reference_values_never_recall_them]]` — the same fix moved
`ArcTan[x]/Sqrt[1+x^2]` to "certified non-elementary" and I was about to accept that
because it *felt* right. `x = Sinh[u]` (substitution checked numerically to 15 digits)
reduces it to `Integral[u/(E^u +- I)]`, which Mathilda independently closes with
`PolyLog[2, .]`. SymPy returning an unevaluated `Integral` proved nothing and did not
count.

## M62 (§2.2.35, v0.253) — three lessons about verification, not about ODEs

1. **A self-referential certificate proves nothing.** The new nonlinear exact-ODE path
   peels a first integral `F` out of the operator part `L` and accepts it when
   `dF/dx == L` exactly. The first cut computed `L` with the wrong sign (`R + g0`
   instead of `R - g0`), so the peel verified happily against its own wrong `L` and
   returned a first integral off by `2 Cos[x]`. The certificate must be anchored to
   something the construction did not produce — here the ORIGINAL residual — or it only
   checks internal consistency. What exposed it was not the certificate but a garbage
   answer two recursion levels downstream.

2. **A categorical correctness rule needs the scope its proof has.** "No answer may
   carry one of the solver's own private `DSolve`` symbols" is true of a *free*
   occurrence and false of a *bound* one: M61's inert definite integral legitimately
   carries its integration variable `DSolve`impT` in the answer. The blanket version
   cost nine §2.2.33 passes, and no amount of thinking about the leak it targets would
   have surfaced that — the cross-section A/B did, in one run. Built, measured,
   withdrawn; the leak (`DSolve`Y` escaping the Bernoulli linearisation) is still open
   and still real.

3. **An early cascade slot makes a new method a liability, not just a gain.** The same
   nonlinear peel claimed two §2.2.34 IVPs that `AutonomousReduction` answers with
   `Tanh[x]`, because `ExactODE` runs long before the nonlinear-2nd-order specialists.
   A new claimant has to be scoped to the cases nothing better reaches — here
   `ncond == 0` — and the way to find out which those are is to run the sections that
   contain them, not to read the cascade order.

A fourth, about measurement rather than correctness: **a bound that is not an upper
bound teaches you to distrust the wrong thing.** `TimeConstrained` refunded nested
time, so every "this method is slow" conclusion in this corpus was really "this method
is slow AND its budget never fired". A two-line repro
(`TimeConstrained[TimeConstrained[<loop>, 30], 3]` → 24.5 s) was available the whole
time; M61 named the bug and deferred it, and three of the five cases I was profiling
turned out to be downstream of it. Check that the instrument works before trusting a
reading from it.

## M63 — "the method is missing a capability" was the wrong diagnosis twice over

Two independent lessons from the same wave, both about *where to look*.

**1. A transcription bug is a correctness bug, and it hides behind the verifier.**
Eighteen records in the gated DSolve corpora were a different equation than the book
printed, because the converter promoted a *parameter* letter to the independent
variable (`y'' - 2a y' + a²y = 0` read as an ODE in `a`). Every mechanism that exists
to catch a wrong answer was blind to it, and necessarily so: the harness
back-substitutes into the record it holds, so a garbled record is verified against
itself and scores PASS. Worse, the garbled reading is usually *also* solvable — the
mis-read logistic IVP `dy/da` solves, the mis-read `y''[a] - 2a y'[a] + a² y[a]` has a
Bessel-type answer — so the only observable symptom is no symptom. Fourteen of the
eighteen had been scoring PASS for many waves.

Three things follow. **The classification column is evidence, not decoration.**
Maple's `_missing_x` is a hard statement that the equation does not contain its
independent variable; reading it turned an unprovable heuristic into a rule with zero
false positives over 495 records. **The completeness argument beats the pattern
argument.** The fix that worked was not "exclude `a`, `k`, `w`" but "the only Latin
letter this step can legitimately contribute is `y`, because every other genuine
spelling was already claimed one step earlier" — and that was checkable: the complete
set of legitimate adoptions across 36 corpora is nine records, every Latin one `y`.
**And four of the eighteen needed no code change at all** — a later converter fix had
already repaired them and nobody had re-run the converter. A tool whose output is
checked in has a second failure mode: the output goes stale while the tool gets
better. `make check-corpus-indvar` now gates the class, and it found the eighteenth
victim (a *system* record, which every hand scan had skipped) on its first run.

**2. "Times out on an equation it should solve" is not evidence that the method
cannot solve it.** `3521`/`3527`/`3599` are upstream-classified `_separable`, spun to
the 8 s wall, and the obvious reading was that `DSolve`Separable` needs an
angle-addition rewrite to see the split. Measurement said otherwise on both counts:
`DSolve`Linearizable` already answers all three from the **original** equation in
0.06–0.11 s, three cascade slots later — and `Separable`'s cost is not in its split
search (the separability zero test is 2.4 ms) but in `Integrate` on its own *sampled*
integrands, 20 s each. The records were never missing a capability; a method was
spending the cascade's whole budget 24 lines before the method that had the answer.

That re-diagnosis changed the fix — and then a second measurement changed it again,
which is the part worth keeping. The obvious repair once you know the cost is in the
sampled integrands is to **normalise before sampling**: `TrigExpand` turns the RHS into
`Cot[x] Cot[y]`, both integrals close at once, and the solve drops from 6 s to 0.08 s.
It was built, it worked, and it was **discarded** — because it makes Separable *claim*
the records, and its implicit twin answers with a relation carrying the sampling
artefact `Cot[2]` where the cascade left alone returns the explicit
`ArcCos[C[1] Csc[x]]` that Mathematica gives. **75x faster was a worse answer.** It also
would not generalise: `TrigExpand` expands multiple angles as well as sums and cannot
reach into a denominator, so on the `Cos[x-2y]/(Sin x Sin 2y)` sibling it half-expands
into a form strictly worse to work with — which took a node-count "must shrink" guard
to contain, at which point the simpler answer was obvious. **Bound the attempt instead
of teaching the method a new identity**: a bound helps every integrand nobody has
thought of, and it recovered a non-trig separable (§2.2.16-1581) and halved two
unrelated controls as a side effect.

The bound's own shape was forced too, and by a loss rather than by reasoning: a
**per-integral** budget cannot serve two measured requirements at once. §2.1.2-1134's
answer legitimately carries an unevaluated `Integrate` and needs ~5 s to get it
*decided*; at 1 s that record is **lost outright**, at 2 s it sits on the boundary
passing or failing with the load, and raising the bound walks the repaired records
toward the 8 s wall because each of the method's two entries pays its own. One
**shared** deadline separates the cases on the quantity that actually distinguishes
them — 1134's integrals cost seconds, 3521's cost twenty — and charges a hopeless
integrand once.

Three process notes from the same wave, each of which cost a wrong conclusion first:

- **Batch-ordered A/B measures load drift, not your change.** Running three reps of
  the old binary and then three of the new showed a consistent +0.3 s that looked like
  wrapper overhead and would have been reported as a regression. Interleaving
  pre/post/pre/post removed it entirely (means 5.52 vs 5.49 s, spread 0.8 s).
  Interleave, always.
- **A latency fix cannot be A/B'd under valgrind on the input it fixes.** The pre-fix
  binary has no bound, so the integrand runs unbounded under a 30x slowdown and never
  finishes. Compare the two binaries on input the OLD one can complete, and measure
  the new path's cost separately.
- **Before touching a slow method, bisect the cascade with the pinned
  `DSolve`<Method>` builtins.** It takes one minute and it tells you whether anything
  already answers the case. If something does, the bug is a budget, not a capability.
  The same bisection then found three PRE-EXISTING unbounded steps the generator had
  been tripping over (`Exact`, `LieSymmetry`, and a 16 s `Homogeneous` spin) — which is
  also why a stress family that varies a coefficient can end up measuring a different
  method's defect than the one you changed.

## M64 — the instrument was the whole job, and three of its four readings were wrong first

The question was simple enough to sound like it needed no instrument: *is the
`Integrate` cascade mis-ordered, with the expensive stages ahead of the cheap ones?*
Answering it took four measurements, and the first three were artefacts of how they
were taken rather than facts about the cascade. The answer, once the instrument was
honest, is **no** — the eight cheap exact stages ahead of the hot pair cost **0.0%**
(0.14 s across 25 aborting integrands), 90.8% sits in exactly two stages, and the
mechanism is not ordering at all but **speculative recursion into the whole cascade**
(`try_linearity` once per `Plus` term, `try_derivdivides` once per candidate kernel,
with the stage `switch` re-running at every depth).

**1. A pinned method is not a proxy for its cascade stage.** The first reading came
from timing `Integrate[f, x, Method -> "<Stage>"]` across the corpus, and it said
DerivativeDivides was ~87% of the cost and Linearity was 0%. Both halves were wrong,
for two different reasons. The cascade's call site is *deliberately* cheaper than the
explicit method — `try_derivdivides` sends only pseudo-elliptic integrands into the
heavyweight Eliminate/Solve search — so pinned time is an upper bound that varies by
integrand class. And `try_linearity` has **no pinned surface at all**, which a sweep
over pinned surfaces necessarily reports as zero rather than as unmeasured. Measured
from inside, Linearity is 43.5% against DerivativeDivides' 47.3%: comparable, and
invisible to the instrument I started with. *A sweep over the surfaces that exist
cannot see the stage that has none.*

**2. Then the profiler itself was wrong three times, each time in a way that still
produced plausible-looking numbers.** It reported 36.7 s of stage time under a 25 s
bound (the cascade recurses, so a stage was charged its callees' time — fixed by
accounting only at `g_integrate_depth == 1`). It charged the hot stage 0.028 s of a
25 s run (the `TimeConstrained` abort unwinds by `siglongjmp`, so the stage that was
*running when the budget blew* — on the only integrands whose cost matters — had no
accounting hook at all; fixed by recording the in-flight stage and flushing it). And
once that was in, a *nested* cascade pass cleared the outermost in-flight record,
losing it again. Three bugs, three sets of totals that each summed to something and
each pointed somewhere. **A profile that does not sum to the wall clock is not a
profile**; check that first, before reading any share off it.

**3. A budget on a cascade must bound the STAGE, not the cascade.** Shipping
`TimeConstraint -> 3` the obvious way — once the deadline passes, skip the remaining
stages — took the 150-integrand classification from **125 closes to 117**. The reason
generalises to any confidence-first cascade: the budget is spent by the expensive
stages in the *middle*, and the stages after them are the cheap ones that close what
the expensive ones just failed to close (PMT 0.27 s mean, PMS 0.34 s). The working
shape lets the deadline abort the long search's *inner* work and keeps walking. Two
near misses in the same family: wrapping a stage boundary in `TimeConstrained` made
the bound exact (3 → 3.00 s) and converted a 0.066 s CLOSE into a 3 s DECLINE; and
arming the budget per `builtin_integrate` entry multiplied it by the evaluator's
fixed-point pass count (`-> 3` ran 30 s), which `eval_toplevel_id()` epoch keying
fixes the same way `dsolve_separable.c` does.

**4. "All tests passed!" is not a pass, and neither is a tail.** I reported all ten
Integrate suites green off their last lines. The suites print `FAIL:` in the body,
then print "All tests passed!" and **exit 0**. Grep the body for `FAIL`; a zero exit
status from a suite that was never written to propagate one is not evidence.

**5. The class gate that looked like the real fix regressed capability, and the
measurement is what said so.** The structurally right idea — recurse only when the
reduced integrand is polynomial, rational, or algorithmically convertible to one — was
built with a four-part predicate and scored **+5 closes / −4**: it lost
`Integrate[x ArcSin[x]/Sqrt[1-x^2], x]` and its ArcCos twin, both previously verified
answers, to unevaluated. It is disabled at both call sites with the predicate left in
place behind `MATHILDA_MAYBE_UNUSED`, because the idea is sound and the *predicate* is
what needs deriving from the reduced integrands the two hot stages actually produce —
not from what the class names suggest they produce.

---

## Numerical-optimisation reliability: the book's stated cause was a hypothesis; measure it (2026-10-03)

Reviewing book §7.11, the stated cause of the hard-corpus reliability gap (2/7 vs SciPy's
4/7) was "the default search budget is small, and the search gives up early on landscapes
that need persistence." The plan's centrepiece followed from that reading:
**restart-on-stagnation** in `nm_de.c`. Built it (gated to the Automatic path, elitist
re-seed, stall-stop), and it **moved nothing** — then made T4 *worse* when a
generation-stagnation trigger was added, because it interrupted a slow but productive grind.

What measurement actually showed, per landscape:
- **Schwefel 5-D** is a *region* problem, not persistence: its optimum is at x≈421, outside
  the default ±10 box, and **without bounds the objective's infimum is below 0** (region
  escalation finds −2368 and still fails the `=0` check). It is only "solvable" because the
  benchmark hands SciPy bounds [−500,500]; given the same bounds Mathilda solves it. Not a bug.
- **Griewank 5-D** and **Rastrigin 10-D** are DE-*strength* problems: the collapse-based
  restart never even fired (a rugged population never collapses to the tight tolerance), and
  more restarts/budget alone (NP=200, 2000 gens) did not crack Rastrigin-10D.

The fix that worked was a **stronger DE**, not persistence — four scipy-style levers, all
gated to the Automatic path so explicit `"DifferentialEvolution"` stays bit-identical:
**current-to-best/1 mutation + per-generation dithered F (U[0.5,1.0]) + 15·d population +
Latin-hypercube init + best-of-4 independent runs** (distinct seeds, keep best, at the driver
level). Each lever earned its place by measurement:
- ctb + dither + 15n: Griewank solved, Rastrigin-10D 4.97→0.99 (→ 3/7).
- **Latin-hypercube init** cracked Rastrigin-10D to 0.0 (separable landscape: stratified
  per-coordinate coverage lets crossover assemble the all-zeros point) — but *regressed*
  Griewank and drop-wave by shifting the single-seed trajectory.
- **best-of-K (K=4)** recovered those: a stochastic global search is seed-sensitive on a
  deceptive basin, so keeping the best of a few independent runs is what makes the default
  robust. Final: **4/7** default (T2,T3,T4,T5), **6/7** given the domain bounds the functions
  are defined on (adds Schwefel, Eggholder — both unbounded-below as written, so solvable only
  *with* bounds); only Bukin N.6 (razor valley) resists, as it does scipy.

The collapse-based restart was *removed entirely*: A/B showed it added ~3× easy-case cost with
zero corpus benefit (it never fired on the rugged landscapes that needed help, and the
generation-stagnation variant made Rastrigin-10D worse by interrupting a productive grind).

**Lessons.**
1. A book/spec sentence naming a *cause* ("small budget, gives up early") is a hypothesis.
   A/B it against the binary before building the mechanism it implies. Here the named cause
   was wrong and its mechanism (restart) was net-negative.
2. "Reliability gap vs SciPy" can be a **harness-fairness** artefact: SciPy was given bounds
   the Mathilda call lacked. Check the problem statements are the same before treating a
   miss as a defect. An unbounded objective may have no finite minimum to "find".
3. Keep an implemented-but-unhelpful mechanism out of the tree. The restart was coded,
   measured, and deleted — simpler and faster than shipping it "just in case".
4. Also: the indexed-variable "41× optimiser penalty" from the same chapter was not in the
   optimiser at all — it was `Sum[]`'s Gosper stage churning Simplify on an opaque-indexed
   summand. Bisect to the actual hot call before attributing a slowdown to the subsystem the
   symptom appears in. (See the memory note on the Sum/Gosper opaque-index guard.)

## Residue keyhole — symbolic exponent interval & the s-vs-p asymmetry (2026-10-04)
- `param_interval` (src/calculus/integrate_residue.c) reads ONLY a bare parameter
  symbol or a numeric constant. For a keyhole exponent, `s = p + 1`, and exactly
  one of `s`, `p` is bare depending on the family: keyhole `x^a R` has `p = a`
  bare, `s = 1 + a` a Plus; rectangular `Exp[a x] R(Exp[x])` has `p = a - 1` a
  Plus but `s` evaluates to the bare `a`. Reading `p + 1` unconditionally FIXED
  the keyhole (Case 12) but broke the rectangular family — mellin_core declined,
  the cascade fell through, and a downstream method HUNG (120s). Fix: read `s`
  when bare+bounded, else fall back to `p + 1`.
- The hang presented as a flaky `integrate_residue_tests` SIGALRM at the 120s
  whole-binary `alarm()` (test_utils.h). It looked like a pre-existing slow suite
  until an A/B: HEAD engine+tests ran in 1.9s, mine in >120s — the regression was
  entirely mine. ALWAYS A/B-time a "slow suite" against clean HEAD before
  attributing it to pre-existing flakiness.

## Residue keyhole — the `Chop[N[...]]` pin is VACUOUS when the method declines (2026-10-05)
- Phase 2 reported Cases 4 & 5 "solved", but on the clean committed binary
  `Integrate[Log[x]/(1+x^6),…,Method->"Residue"]` DECLINED (returned the
  unevaluated `Integrate[...]`). The committed test `check_eq("Chop[N[Integrate[
  …Method->"Residue"] - ref]]", "0")` passed anyway — because `N[]` of an
  *unevaluated* `Integrate` falls back to NIntegrate, which numerically equals
  `ref`. The test exercised NIntegrate, NOT the residue method. A decline that a
  fallback silently covers is exactly `[[feedback_decline_with_a_fallback_is_a_silent_wrong_answer]]`.
  FIX THE TEST SHAPE: pin `{FreeQ[r, Integrate], Chop[N[r - ref]]} == {True, 0}`
  so a decline (Integrate head survives) fails loudly. Verified both ways with an
  A/B against clean HEAD before concluding it was pre-existing.
- Root cause of the decline was NOT the residue algorithm (it computed the right
  value) but the CLOSING: `a0_keyhole_log` used `Simplify[RootReduce[Re[I_k]]]`,
  and `RootReduce` turns the poles `(-1)^(1/6)` into `Root[…]` objects whose
  `Arg` never simplifies, leaving an unresolved `Re[Root…]` that failed the
  real-scalar gate. The keyhole sum is `Σ (klog z_l)^k Res`, klog carrying
  `Arg[z_l]`; it collapses to a clean closed form ONLY if `Arg` reduces exactly
  on the roots of unity — which Mathilda did not do (`Arg[(-1)^(1/6)]` stayed
  symbolic). Fixing `Arg` on root-of-unity constants (src/complex.c,
  `arg_turns_of`) + closing with `ComplexExpand` instead of `RootReduce[Re]` made
  Cases 4/4b return clean `-√3 π²/18`, `-√2 π²/16`. The enabling fix was a core
  `Arg` gap, not residue-specific code — look for the general obstruction behind a
  "method declines on a whole family" symptom.
- `Residue[essentialSing, {u,0}]` returns UNEVALUATED (head `Residue`), not a
  wrong 0 — so an essential-singularity residue (Tier C) must read the Laurent
  coeff directly: `Res[g,0] = Coefficient[Normal[Series[g /. u->1/w, {w,0,1}]], w, 1]`.
  Works for entire-in-(1/u) integrands (e^{1/u}, cos(1/u²)); for a *pole* at 0 of
  an entire-in-u integrand (e^{2u}/u^4) use ordinary `Residue`/`residue_compute`
  (the 1/w substitution would turn e^{2u} into the essential e^{2/w}). Try the
  ordinary residue first, fall back to the 1/w-Laurent form.
- CORRECTION (2026-11-28): the 1/w coefficient is the u^-1 coefficient of the
  Laurent series at INFINITY, i.e. the SUM of the residues at every finite
  singularity, not Res at 0. `E^(1/u)/(u - 1/2)` double-counted the pole at 1/2.
  Res_0 = that coefficient minus the other poles' residues. And a residue sum is
  only the residue theorem once EVERY singularity inside is classified:
  `1/(1 + E^Sin[x])` becomes `1/(1 + E^((u-1/u)/(2I)))`, whose zeros accumulate
  at 0; summing "u = 0 and the polynomial roots" silently dropped them (0 for
  3 Pi/8). `res_classify_punctured` now requires an analytic-on-C\{0} numerator
  and a polynomial (times E^L) denominator, and declines otherwise.

## Nasser v0.354 DSolve report — "an automatic answer is a solution" (2026-10-12)
- **A test residual built with the APPLIED-form rule is vacuous.** `(y'[x] + … ) /.
  DSolve[…, y[x], x][[1]]` substitutes `y[x] -> body` but leaves `y'[x]`, so the residual
  is genuinely nonzero — and `PossibleZeroQ` still said True because `C[1]` is never
  sampled (unsampled residue → UNKNOWN → True). Thirty such checks in `test_dsolve.c`
  were passing vacuously. RULE: a residual check substitutes the PURE-FUNCTION form
  (`DSolve[…, y, x]`), and instantiates `C[k]` when the verdict must be decided.
- **`PossibleZeroQ` does not sample `C[k]` (or any undefined-head application).**
  `PossibleZeroQ[C[2] - 1]` is True. Abstracting atoms to symbols is the obvious fix but it
  flips verdicts everywhere a C[k]-carrying identity holds only on part of the domain
  (Solve corpus: 13 Log-branch `ConditionalExpression` answers; DSolve: the `Sqrt[(C e^x
  -1)^2]` IVP branch, a Whittaker answer) — reverted; it needs its own campaign. Inside a
  method, substitute plain symbols for C[k] yourself before a zero test you rely on.
- **A sign/parameter walker that only recognises EXPR_SYMBOL is a wrong-answer source.**
  `intsimp_sign_pos_assumption` gave `c[2]` sign 0, so `Integrate[1/(c[2]-u^2),u]` was 0.
  When a "parameter" predicate is written, ask what it does with `C[2]`/`f[a]`.
- **Run soft (non-fatal) variants of fail-fast suites to see the whole list**: compile the
  test file with `ASSERT_MSG` redefined non-fatal and `alarm` neutralised
  (`#define alarm(x) alarm(0)` after `<unistd.h>`), A/B against a HEAD worktree build.
  The 120 s suite alarm silently truncates both runs under load.
- **A cascade-ordering "backstop" that returns a reduction (F(y,y')==C) pre-empts a later
  full solution** — check what the slots behind a new backstop would have answered.

## Integrate leaked `Power::infy` from PossibleZeroQ's sampler (2026-10-12, v0.362)
- **An internal numeric probe that leaks `Power::infy` is a `Check[]` wrong-answer, not
  stderr noise.** `Integrate[1/Sqrt[Coth[x]], x]` printed two `Power::infy` and returned
  the right antiderivative — but `Check[Integrate[…], MARKER]` returned `MARKER` because
  the leak was *noted*. The mute that fixes it is `arith_warnings_mute_push/pop`
  (`g_arith_warnings_muted`), which suppresses BEFORE `mth_msg_note_fired()`; a plain
  `mth_msg_suppress_push` (Quiet depth) only hides the print and still corrupts `Check`.
- **Fix the SHARED probe at its root, not each caller.** The leak was `PossibleZeroQ`'s
  Schwartz–Zippel sampler (`evaluate_rung`, `src/zero_test.c`) running un-muted — a bare
  `PossibleZeroQ[1/x]` leaked too. One wrap there fixed `differentiates_back`, Goursat's
  `is_zero`, Simplify, DSolve, Limit and direct user calls. The user's steer ("the numeric
  probes should be PossibleZeroQ; have we hacked around it?") is the diagnostic: the
  hack-around is a BESPOKE `N[…]` probe; the proper probe just forgot to mute. I had
  initially planned to wrap each caller — wrong altitude.
- **Localise A-vs-B with black-box signal when you can't instrument** (plan mode forbade a
  rebuild): a stable leak COUNT across 15 runs ⇒ deterministic probe (not random sampler);
  a radical integrand that realifies ArcTanh WITHOUT leaking ruled out the realify probe.
  Both pointed at the deterministic PZQ sampler before a single wrap was written.
- **Single-exit wrapper for a mute across a function with many early returns**: rename the
  body `fn_core`, make `fn` do `push; r = fn_core(...); pop; return r;`. No per-return
  pop to forget.
- **Always keep a genuine-signal control in the verification**: `1/0`, `1/(x-x)` must
  still warn and still be caught by `Check` after the fix — proves the mute is scoped to
  the probe, not blanket. See memory [[feedback-internal-numeric-probe-must-mute-arith-warnings]].

## 2026-10-15 — Parser segfault `f[x,[x]]` (issue #89): over-scoped verification
- **Mistake**: ran the full ctest suite for a parser change that only rejects invalid
  input, then spent ~30 min A/B-ing pre-existing `dsolve_corpus` failures (they fail
  identically on HEAD).
- **Rule**: scope verification to what the change can reach. An error-path-only parser
  change → parser test binaries + a regression unit test + a valgrind run on the error
  path. Full suite only when valid-input parse/eval/print behaviour changes. See memory
  [[scope-tests-to-change]].

## 2026-10-15 — The next 500 of Nasser's corpus (§2.2.41–§2.2.45, M69–M73, v0.412–0.416)
- **Warm-memo hid a cold Integrate spin (×3)**: `∫Sec·Tan²` read 0.00 s because a prior
  related integral in the same process had memoised it; it is 12 s COLD. Measure a suspect
  integral FIRST in a fresh process (or trust the fork-per-case corpus runner, which is cold
  per case). Memory [[feedback_integrate_warm_memo_hides_cold_spin]].
- **User hint reframed the diagnosis**: told that `Integrate[Sec·Tan², Method->"RischTranscendental"]`
  closes in 1.8 s. The integral was not slow — the Integrate Linearity stage (stage 9)
  thrashed a trig-rational (TrigReduce can't clear a trig denominator) *before* the cascade
  reached Weierstrass (stage 11, ~0.03 s). Fix = gate Linearity off for a rational-trig-of-x.
- **An over-broad guard regressed a sibling; narrowed it**: gating Linearity off for "any
  integrand containing a trig denominator" broke §2.2.35-3461 (an `Exp/Log/parameter` body
  only Linearity closes). Narrowed to a pure `Sin^a Cos^b` monomial (v0.414), then to a true
  rational-trig-of-x excluding Exp/Log/params (v0.415). Always A/B the fix on sibling sections.
- **A new recursive cascade method must be top-level-only**: `DSolve`InverseOrientation`
  (reciprocal x(y) solve) recurses the whole engine; firing it inside a nested
  change-of-variable sub-solve added its latency and tipped a 6 s solve (§2.2.44-4323) over the
  8 s wall. Gate `g_dsolve_depth <= 1`, run last, verify-gate, and add an env killswitch for A/B.
- **g_dsolve_depth leaks on TimeConstrained abort**: a DSolve aborted mid-cascade skips the
  `g_dsolve_depth--`, so a later case in the SAME process sees elevated depth (a top-level-only
  method then wrongly declines). Harmless in the fork-per-case runner; a REPL confound. Confirm
  a single-process anomaly by re-running the case ALONE in a fresh process.

## 2026-10-17 — The next 500 (§2.2.46–§2.2.50, problems 4501–5000)
- **A cleaner intermediate can EXPOSE a latent wrong answer elsewhere (×3).** The
  structural separable split (no sampled `Csc[4]` constants) let `Solve` invert
  `ArcSin[y] == t^2/2 + C` explicitly — a branch-invalid `y == Sin[..]` that was a FAIL
  on two IVPs; HEAD only "passed" because its sampling artefacts made `Solve` fail.
  Likewise it routed §2.1.2-934 into an Integrate whose input went through `Together`,
  exposing that `Together`/`Cancel` rewrote `Log[x^2] -> 2 Log[x]` and
  `Log[-w] -> I Pi + Log[w]` (value-changing), and §2.1.2-268 into a pre-existing
  `Factor` SIGFPE (unchecked int64 overflow in `upoly_div_exact_z`). Every one of these
  was invisible until a fix changed the path. ALWAYS full per-record A/B vs a HEAD
  binary after a general fix — gate totals hid all of them (net +33 with 8 losses).
- **The corpus harness reads a wrong general solution as UNEVAL, not FAIL** (a BAD
  residual with C[k] left is "UNFIT"). §2.1.2-934's y-component was numerically WRONG
  yet scored U. When a record flips P→U after a change, check the residual by hand —
  it may be a wrong answer, not a decline.
- **`ds_has_radical_power` counts `E^Y` and symbolic exponents** — not a root test.
  A gate meant for "√ in h(Y)" must test `Sqrt`/`u^(p/q)` explicitly (it declined every
  exponential separable, §2.1.2-934).
- **Prefer a decision that is checked, not structural, for branch validity.** "Inversion
  removed the radical ⇒ branch-only" was wrong for `ArcSinh` (Sinh is valid on every
  branch, §2.2.33-3257). Sampling the constant at several values through the numeric
  reject filter decides it per equation.
- **A second-pass method preserves HEAD byte-identically.** The system VoP trig rewrite
  helped 4550/4575 but broke 1439 (verify could not discharge Log[1+Tan^2]). Running
  the original assembly first and the rewrite only as a fallback pass keeps every
  previously-closing system unchanged.
- **Probe each changed record ALONE before calling it flutter.** 268/712 looked like
  8 s-wall flutter (7 s solves) but were deterministic crashes in the fork.
- **A nested sub-solve can carry C[k] in its coefficients** (ReducibleFirstIntegral's
  `y' == C[1] y + y^2`); a method that mints its own C[1] must not run there, and a
  particular-solution search must prefer y_p == 0 when q0 == 0 (Bernoulli form).

## 2026-10-17 (b) — The next 500 (§2.2.51–§2.2.55, problems 5001–5500)
- **I hit the documented probe-loop trap again.** `Do[..., {b, branches}]` over
  branches that themselves contain the parameter `b` gave `$RecursionLimit` on eight
  records, and I nearly filed it as a DSolve recursion bug (an investigator caught
  it). Rule: in EVERY probe script, iterate with `$`-prefixed names (`$br`, `$w`).
- **Unordered argument evaluation is a use-after-free.** `ds_call2(H, f(expr_copy(v)),
  g(v))` — one argument copies `v`, the other consumes it — is unsequenced in C; at
  -O3 the consumer ran first and the copy read freed memory (a corrupt tree, then a
  stack overflow in eval). Split every copy-then-consume of one Expr into separate
  statements.
- **After a `siglongjmp`, a non-volatile local is NOT safe at -O3**, even one written
  only before the setjmp: the new unwind-counter restore read a clobbered count and
  dereferenced NULL. Mirror the surrounding code — mark every post-jump local
  `volatile`.
- **A TimeConstrained timeout leaves every C nesting counter raised.** `g_dsolve_depth`
  stuck at 2 after one aborted nested DSolve, which silently disabled every
  top-level-only method (InverseOrientation, HomogeneousG) for the rest of the
  session — invisible to the corpus harness because it forks per case. Fixed with
  `tc_register_unwind_counter`; any new depth/re-entry counter should register.
- **The zero test certifies asymptotic agreement as identity with symbolic
  exponents** (`x (a + x y^n) y' + b y`: both sides of a wrong separable split tend to
  `-b/(x^2 y^(n-1))` at large n). The accepted wrong split (a) spent Separable's
  whole shared budget, starving every NESTED Separable of the same top-level solve,
  and (b) had produced three WRONG answers (5005/5007/5008) that the corpus harness
  scored PASS. A structure accepted on a zero-test TRUE needs an independent numeric
  screen that also samples the PARAMETERS.
- **A per-top-level budget is shared with nested sub-solves.** One method wasting it
  at depth 1 makes the same method decline everything at depth 2 — HomogeneousG's
  autonomous u(t) solve (0.03 s standalone) aborted at 5 s in the cascade. When a
  nested solve is mysteriously slower than standalone, look for a shared budget/memo.
- **A new early candidate must not claim a whole class another method owns.**
  `mu(Y/x) = 1/(x M + Y N)` exists for EVERY homogeneous equation, so Exact's new mu(u)
  test took class A away from DSolve`Homogeneous (three timeouts). Gate new
  candidates on "not already some other method's class", and bound their follow-on
  integrals.
- **The matcher committed to the first assignment of a nested pattern** (a nested
  `match_internal(..., NULL)`), so `IntegrateTable[a_ f_, x_] /; FreeQ[a, x]` missed
  whenever the variable's power sorted first — the root of several "Exact spins"
  records. Fix in the matcher (continuation), not in each caller.

- **A widened recogniser goes in a late slot.** Bernoulli retried on `Expand[F]` and Exact
  gained a μ(u) family. Both were first added *inside* the early method, and the full A/B
  showed 14 per-record losses. The logistic IVP took 9 s instead of 0.006 s, and
  `y'' == (x+y')²` lost its explicit reduction to an implicit μ(x+p) relation. The gate
  totals stayed level because the gains hid the losses. As separate late slots
  (`BernoulliExpanded`, `ExactMuU`) the batch loses nothing.
- **Rerun the A/B after the HEAD under it moves, and run both sides under the same load.**
   Two HEAD runs differed on 13 records with no code change. Only a gain that neither
   HEAD run passed counts, and a loss counts only if it reproduces in an isolated rerun.
- **Every P→U against HEAD gets a residual check.** Seven of the nine were HEAD wrong
   answers. A sampled constant had leaked into the family (`3^(2n)`, `7^n`); residuals
   were 1–36.

## 2026-10-18 — FactorInteger rebuild (v0.452–v0.453)

- **"Leave method X for later" means "don't optimise X", not "don't wire X".** The user
  deferred BlakeRationalBaseDescent's optimisation. I first read that as excluding it
  from the FactorInteger`name entry points, and the user corrected me. A deferred
  method still gets its entry point, docstring and tests; only the tuning waits.
- **A library's own RNG is a determinism leak.** GMP-ECM draws sigma (ECM) and x0
  (p-1, p+1) from a time-seeded generator when they are 0. The same call factored F7
  in one run and missed it in the next. Every random choice must come from an n-seeded
  generator, set explicitly.
- **A randomised sweep finds what curated tests cannot.** `verify_methods.py` (random
  shapes × sizes × methods, verified with sympy) found three real bugs:
  - GMP-ECM segfaulting on a p-1 seed that shares a factor with n;
  - SQUFOF failing for 10% of 60-bit inputs (kN overflow);
  - CFRAC looping for ever on a degenerate (N, k).
  Run it after any change to the module.
- **When a solver keeps failing, reproduce it independently before patching.** CFRAC's
  all-trivial dependencies looked like a bug in the GF(2) code. A 40-line Python
  reproduction showed the mathematics itself is degenerate for k = 2, so the fix is to
  switch multiplier. The first restart attempt still failed because the old relations
  stayed in the matrix.
- **Worker threads must never take TimeConstrained's deferred jump.** The guarded GMP
  allocator longjmps to the main thread's jmp_buf from whatever thread allocates.
  Parallel QS/ECM workers allocate constantly, so the safepoint now jumps only on the
  main thread, and the main thread waits in pthread_join during a region. Also,
  ITIMER_PROF budgets are process CPU time: N threads consume them N times faster.
- **Profile before optimising a "slow method".** Twice the cost was not where expected:
  - 3 of a 30-digit QS run's 5 ms was the Knuth–Schroeppel multiplier
    (14,000 `mpz_kronecker` calls);
  - named methods on words were dominated by a perfect-power test trying every
    exponent up to 63.

## 2026-10-18 — Mathar integral corpus: what mining an external table found

- **A "missing cofactor = 1" fallback is a silent wrong answer.** FactorSquareFree
  computed `missing = P / (content * factors)` and, when that division was not
  exact, substituted 1 -- returning a product unequal to its input. Any routine
  that reconstructs its input from computed pieces must treat an inexact
  reconstruction as failure and return the input unchanged.
- **"Is it a number?" predicates must know about bigints.** `is_number` in
  poly.c accepted int64/Rational/Real but not EXPR_BIGINT, so a coefficient above
  2^63 was enrolled as a polynomial VARIABLE and every downstream decision
  (squarefree, gcd, content) was made on a bogus multivariate polynomial. Test
  every structural predicate with a > 2^63 literal.
- **One sample point does not classify a symbolic root over a region.** Radical
  root expressions swap identities across a curve inside the assumed region
  (a^2 = b for 1/(1 + 2a x^2 + b x^4)). Re-derive at a few more points of the
  region and require agreement.
- **A stage must decline integrands outside its class.** ParallelMixedTower
  "integrated" g[Cos[t]] by treating it as a constant and leaked its tower
  variable. Gate on the kernel set the method actually models, and reject a
  result that names a symbol absent from the input.
- **Never type a reference value from memory, even one just seen.** The first
  regression test failed on a recalled 0.850109347 (true 0.8501088462); take
  references from Mathematica every time ([[feedback_verify_reference_values_never_recall_them]]).
- **Shared tree: a concurrent session's commit can swallow your hunks.** The
  v0.457 FactorInteger commit included my CMake registration of a test whose
  source was still untracked -- a clean checkout would not configure. Commit a
  CMake registration together with the file it names, early.
- **A TimeConstrained unwind must not free values that in-flight code may still hold.**
  `mth_block_depth_unwind` restored the Blocks it jumped over and freed their
  installed values immediately; a ParallelMixedSpecial memo Association freed
  that way was read again later in the same Integrate call, which caused segfaults on eight
  corpus integrals, timing-dependent. Fix: park unwind-restored rule lists and
  free them at the next top-level statement (`mth_block_graveyard_flush`).
  Diagnosis that worked: a debug copy with the node pool never reused, freed
  nodes poisoned (type 99, refcount 0) and the top-level free site recorded in
  the node; then a `DEBUG dead arg` print in evaluate_step and a Block-restore
  log with pointers/refcounts. Guard Malloc and a plain no-pool build did NOT
  reproduce it (timing). Find a deterministic reproducer first (M6534's
  numeric instance, ~20 s) and use it as the acceptance test.

## 2026-10-19 — parser changes: run the parser suite only (issue #101)
- Correction: started the full `*_tests` loop after the prefix-`+` parser fix.
  The user considers `parse_tests` + `parser_precision_tests` comprehensive for
  any parser change, including changes to how valid input parses.
- Rule: for a `src/parse.c` change, add cases to `tests/test_parse.c` and run
  only the two parser binaries.

## 2026-10-19 — no "Mathematica" in source code or commit messages
- Correction: the number-theory review (v0.470–v0.473) wrote "as in
  Mathematica 14", "/* MMA */" and "(wolframscript)" into comments, docstrings
  and tests, and named Mathematica in the v0.471 commit subject. The user
  wants none of it in source code or commit messages.
- Rule: describe the behaviour on its own terms ("a negative modulus stays
  unevaluated"), or say "verified against the reference". Before every commit,
  grep the staged diff's added lines for Mathematica / Wolfram / MMA / WL
  (ignore "COMMAND" in CMakeLists).

## 2026-10-19 — "pattern matcher bug" that was a parser bug (issue #102)
- The report was `MatchQ[f[1, 2, g[]], f[__, n_*a:_g]]` giving the wrong answer.
  The matcher was correct. `n_*a:_g` parsed as `Optional[n_*a, _g]`, because
  `:` was an ordinary infix operator, whereas the reference takes its left
  operand at atom level.
- Rule: for any matching bug, first print
  `FullForm[ToExpression[src, InputForm, Hold]]` of the pattern and compare it
  with the reference's parse. Then hand-enter the intended tree (`n_*(a:_g)`) and
  check whether the matcher already gets it right.
- Hand-written corpus expectations rot. Five rows of
  `tests/match_stress_corpus.m` (the Alternatives `{1, y}` row and four
  OrderlessPatternSequence rows) had been written from memory, were wrong, and
  pinned the bugs in place. For pattern semantics, generate expectations from
  the reference kernel (`tools/gen_match_exhaustive_corpus.py`); never type
  them in.

## 2026-10-21 — BitXor (v0.508): three mid-task corrections
- **"No mentions" includes euphemisms.** A test header and a source comment
  named the external reference kernel through a stand-in ("the reference
  system", plus the name of its command-line tool). Both were rejected: the
  user wants no mention of that product, its language or its tools in any of
  our edits. Rule: no provenance phrase of any kind in source, tests, docs or
  changelog. Before declaring done, run the pre-commit name grep kept in
  harness memory, extended to catch stand-in phrases. Doc code fences in new
  sections are plain triple backticks.
- **Integer-only heads emit `::int` for a concrete non-integer.** The reference
  leaves `BitXor[2.5, 3]` silently unevaluated, but the user wants an error
  message. Rule: a concrete non-integer number (Real/Rational/Complex) still
  present after any simplification gets `Head::int: Integer expected at
  position k in call.` through `mth_message`. Symbolic arguments stay silent.
- **Bignums are a first-class surface, not a fallback.** Every path must
  handle them: the combined constant in a symbolic call, BitNot extraction,
  and a bignum scalar beside a packed array (which falls to the List path).
  Normalise a result that fits back to int64.
- **Never hand-compute a bignum expectation.** Two bignum values typed into
  the BitXor tests were wrong, and the batch check against the reference
  caught them. Generate every expectation, don't type it in.

## 2026-10-21 — Scope an evaluator change to the evaluator suites (Thread::tdlen, v0.514)

- **Correction:** "We should only need to run the evaluator unit tests, not the
  entire test suite." For a change in `src/eval.c`, run `eval`,
  `eval_eager_exit`, `eval_timestamps`, `evaluate`, `core`, `thread`,
  `mapthread`, `unevaluated`, and the suites of any other touched file. Don't
  run all ~560 binaries.
- **A/B baseline:** configure the HEAD worktree `-DCMAKE_BUILD_TYPE=Release`.
  Otherwise asserts abort at the first FAIL and the counts aren't comparable.
- **Validate the runner on one binary first.** A broken `xargs sh -c` quoting
  produced no logs at all, and "0 failures everywhere" looked like a pass.
- **Never `git stash` in this shared tree.** It also stashes other sessions'
  uncommitted work. Build a HEAD worktree instead.

## 2026-10-21 — Check the reported mechanism with FullForm before fixing it (Collect patterns, v0.516)

- **The report:** "Sqrt[x] should evaluate to Power[x, 1/2], not the other way
  around." In fact `FullForm[Sqrt[x]]` was already `Power[x, Rational[1, 2]]`.
  `Sqrt[...]` is printer output only. The real bug was that `Collect` compared
  keys with `expr_eq`, so it never matched a pattern key. Rule: when a report
  names a representation as the cause, check it with `FullForm` / `MatchQ`
  first, then fix what actually fails.
- **A new key-expansion path brings old concrete-key bugs into reach.** The
  `Sqrt[_]` → `Sqrt[2]` expansion exposed a separate bug: the integer
  coefficient `2` was read as `Sqrt[2]^2`. Re-run the existing corpus after a
  widening change. Look for a soft `FAIL:` line even when the binary prints
  "passed".

## 2026-10-21 — A buffer fast path's decline must fall back, never return the input (AppendTo / Part-assign on packed, v0.522)

- **Silent no-op class.** `AppendTo` tested its target for `EXPR_FUNCTION`, and
  `nd_part_assign` handed back the array unchanged when `ndarray_part_set`
  declined. Both turned "this representation is not handled here" into "the
  assignment did nothing". Rule: on a decline, a fast path returns NULL and
  the caller runs the general path. Returning the input as if it were the
  answer is never a decline.
- **A `HoldFirst` head that evaluates its own target bypasses the transparency
  gate.** It sees `EXPR_NDARRAY` where every gated head sees a List. Grep such
  heads for `->type != EXPR_FUNCTION` guards.
- **Look for the sibling bug in the same function.** The packed-array probe
  also exposed a flat `rhs_idx` counter that distributed a List rhs wrongly on
  plain lists. Diff a few multi-axis spec shapes against wolframscript, not
  just the one reported.

## 2026-10-21 — A workaround comment that says "deliberately" can mark a coupling to a bug (`$` context resolution, issue #104, v0.523)

- **Root cause.** `context_resolve_name` returned every `$name` bare, before
  it looked at `$Context`. Under ParallelMixed this showed up as "context
  injection prefixes functions but not variables". That was recorded as
  divergence F10, and integrate.c Blocked the bare `$SpecialTimeBudget`
  "UNQUALIFIED deliberately". The real cause was the `$` shortcut. Rule: when
  code or a doc explains a quirk with "deliberately" or "measured", grep for
  that explanation before you fix the resolver underneath it. Here, removing
  the shortcut would have silently changed the cascade budget from 10 s to
  45 s.
- **The init-time System flag is not a display predicate.** `intern_is_system`
  also covers scratch names that C code interns (`x`, `y`, `t`). Trust it only
  for System-shaped names (a leading `$` or a capital).
- **`Context` is `HoldFirst`; `Context /@ {...}` is not.** The list is
  evaluated first, so `$Version` arrives as its string. Probe with direct calls.
- **The context_tests harness printed `FAIL:` and still exited 0.** Grep test
  output for `FAIL:`; don't rely on the exit code.

## 2026-10-22 — Simplify of Bessel contiguous orders; Factor kernel substitution (v0.534)

- **Derive simplification targets from first principles. Never take them from
  wolframscript.** User correction. The target and every test expectation come
  from the defining identity (DLMF recurrence, ODE, derivative rule), and each
  one gets a numeric check at sample points. Mathematica's own Simplify leaves
  `J[n+1] - 2n/x J[n] + J[n-1]` alone, so using it as the oracle would have set
  the wrong target.
- **A fix for one reported expression is not done until it is general.** User
  correction. Build a corpus of 50 or more cases spanning the whole function
  class (all kinds, rational, integer, half-integer and symbolic parameters,
  scaled arguments, derivatives, ODEs, round trips, and negatives that must stay
  unchanged). Run it as a script first. The first corpus run found a real gap
  that the single repro hid: symbolic powers `x^n` need `Expand`, not
  `Together`, to cancel.
- **Tail-only test checks hide failures.** I read the last 3 lines of each
  suite, and `factor_baseline_tests` had died at an assert with no "passed"
  line. For every suite, require the "passed" line, check rc, and grep `^FAIL`.
- **Fresh-symbol substitution must preserve variable order.** The factoriser's
  sign convention follows the variable order, so a fresh name sorting
  differently from the kernel it replaces flips `-(…)` vs `(…)`. Sort the
  kernels canonically and use a prefix that sorts after ordinary symbols.

## 2026-10-23 — Special-function Simplify engine (v0.536)

- **The numeric cross-check finds bugs outside the code under test.**
  `Beta[a, 1 - a] - Pi/Sin[Pi a]` failed at a = 6/5 because exact `Csc[Pi/5]`
  was wrong (fixed separately as v0.535). When a derived identity fails
  numerically, test each side on its own before blaming the derivation.
- **`Together` maps into function arguments and exponents.** It turns
  `Gamma[x + 1/3]` into `Gamma[1/3 (1 + 3 x)]`, `w^(7/2 + a)` into
  `w^(1/2 (7 + 2 a))`, and `Csc[Pi a + Pi b]` into `Csc[Pi (a + b)]`. Any pass
  that matches kernels structurally after `Together` needs a normalisation
  step, or kernels with equal values stop matching. That includes
  `PolynomialReduce` generators.
- **The evaluator leaves `-(a + b)` undistributed and folds odd functions only
  for `-x`.** Erf[-I x], FresnelS[-1/3 - x] and Log[-(-2 + 3x)] all survive.
  Reconcile spellings in one normal form, not in each rule.
- **Bottom-up Simplify hands passes subexpressions.** A pass's output must use
  the spelling the outer input uses (`Pi (a + b)`, not `Pi a + Pi b`). Otherwise
  the outer level sees two kernels where there is one.
- **An identity that fails on a real half-line must be gated**, for example
  Landen on (1, ∞), Ci reflection off the positive reals, and Ci(iz) in the
  second quadrant. Probe every identity in all four quadrants and on the cuts
  before deciding it is unconditional.
- **Greedy per-family adoption misses joint cancellation.** Pascal's rule spans
  three Gamma families, and each rewrite alone raises the score. Try the
  all-families canonical form first, and use greedy adoption only as a
  fallback.
- **Test sample points must avoid poles of the identity.** For example,
  `Sin[Pi w/2] Gamma[1 - w]` at integer w is 0 times a pole. Numeric checks
  must also be relative: `Erfi[x^2]^2` is about 1e109.
- **A pass you didn't see link is not a pass.** After editing a test file,
  confirm the binary relinked (`Linking C executable`) before trusting
  "passed". `test_polynomialreduce.c` had FullForm expectations written in
  StandardForm, and a stale binary reported success. The bug was caught only
  on the next full run.
- **A copy and a consume in one call is a use-after-free.** For example,
  `three_term(M, f(sf_cp(den)), g(den))`: C leaves argument evaluation order
  unspecified, and GCC evaluated the consuming argument first. Build owned
  temporaries in separate statements.
- **Reflections that map class c to -c (mod 1) need a class-preserving
  canonical sign.** This applies to BesselK, ChebyshevT/U and LegendreP alike.
  Flipping on "the order reads negative" splits one family into two.

## 2026-10-23 — issue #108 (ToExpression line statements): test scope, again

- **Run only the suites the change touches, never the whole tree.** For a
  parser + `ToExpression` change that means `parse_tests`,
  `parser_precision_tests`, `tostring_toexpression_tests`, `core_tests` and
  `stringfns_tests`, plus new cases in `tests/test_parse.c` and a
  wolframscript diff. I ran all 572 binaries and began a HEAD-worktree A/B of
  the ~50 pre-existing failures (for example `upvalues_tests` expects
  `mod70[3,5]` with no space). That was wasted time and gave no signal about
  the change. The user corrected it.

## 2026-10-24 — Don't launch the full suite for a scoped change (again)

I started a full HEAD-vs-new A/B of all ~585 test binaries (DSolve corpus included) for the SparseArray functional-heads work. My reason was that it touched "core paths" (eval.c listable_sparse, iter.c, part.c). The user asked: "If DSolve doesn't use SparseArray, then why are we running its test corpus?"

Rule: the full suite is only for Plus/Times/Power canonical-form changes. For anything else, run the binaries for the heads actually touched: grep `tests/test_*.c` for the heads and files changed. Add the static audits and the wolframscript diffs. A change to a shared file is not a reason to run everything.

## 2026-10-27: an NDArray branch in a builtin trips check-packed-aware
v0.6034 added a visible-NDArray branch to Equal/Unequal and was pushed without
`make check-packed-aware`; the Linux CI job failed. Any edit that adds
`is_ndarray(` or `ndarray_delist_and_reeval` to a builtin must run the CI
`check-*` targets locally (c99, messages, packed-aware, menu-ids,
pipe-protocol). The audit attributes code to the preceding `Expr* NAME(`
definition, so a non-Expr* static helper is charged to the builtin above it.

## 2026-10-27: test scope matches change size
- A trivial fix (a missing `case` in `expr_head` / `blank_head_matches`) gets its own suite only (compiledfunction_tests,
  patterns_tests). Do not run the full ctest, and never investigate an unrelated suite's flake (dsolve_tests under
  -j10 load) mid-task. Note it in tasks/todo.md and move on.

## 2026-10-29 — Test scope for a matcher change (issues #115/#116)
- Correction: I started a full `ctest` build for a pattern-matcher change; the user
  said only the matcher suites are needed. Rule: for `src/match.c` / FreeQ /
  MemberQ changes, build and run only `match_tests`, `match_extensive_tests`,
  `patterns_tests`, `replace_tests`, `replaceat_tests`, `funcprog_through_tests`,
  `freeq_memberq_tests`, plus `bench_match` -- `make <targets>`, never the whole tree.
- `tests/` carries a stray in-source `CMakeCache.txt`; `cmake <src> -D...` from a new
  dir silently reconfigures IT. Always use `cmake -S tests -B <dir>`.

## 2026-10-29 — Trager port (.m): Mathilda-language pitfalls that cost debugging time

- `{a[[i]], a[[j]]} = {a[[j]], a[[i]]}` is a SILENT NO-OP in Mathilda (no message); swap
  with `a[[{i, j}]] = a[[{j, i}]]`. It made kRowEchelon/hnf throw kInvZero far from the cause.
- `Module[{x = B["x"], d = Exponent[p, x]}, ...]`: initialisers see the OUTER x, not the
  local being defined. Compute dependent locals in the body.
- `SelectFirst[list, crit, throwSomething[]]` evaluates the default eagerly: it threw
  before searching. Use a sentinel default and test afterwards.
- `Return[...]` inside a nested `Module` returns only from the inner Module; the outer
  function carried on with garbage. Split into separate functions instead.
- `PossibleZeroQ` has false negatives on nested radicals (D of the (x^4+1)^(-1/4) answer,
  zero to 100 digits): pair it with a high-precision numeric check rather than declining.
- A top-level `r = ...` in a test script with `Trager`Private`` on $ContextPath binds the
  private symbol `r` -- use distinctive names in tests.
- (2026-10-30) A scripted edit built `old = s[s.index(A):s.index(B)]` and then `s.replace(old, new)`: when B
  came before A the slice was EMPTY, and replacing "" inserted `new` between every character (TorsionModP.m
  grew to 370k lines). Always `assert s.count(old) == 1` -- including for computed slices.

## 2026-10-30 — Trager slowdowns: profile first, no caps, and hand-computed expectations

- Correction (user): "We shouldn't have any hard coded degree caps. If an integral is genuinely that difficult it
  should just run and take longer, not give up heuristically." I had just proposed keeping `MaxFieldDegree = 32`
  after measuring that 64 was slow. Rule: in a decision procedure a cap is a give-up, not a policy. Prove the loop
  terminates (finitely many bad points, Chebotarev density, Weil bound, finite splitting field) and leave it
  unbounded; turn "the search may be long" into a GROWING search (BSGS bound x16) so cost tracks the answer, not the
  worst case. Strategy thresholds and presentation limits are fine; heuristic methods (Kauers) keep theirs.
- The profile beat the notes: the open items said "order 21 needs faster class arithmetic over the residue field",
  but a per-function DownValue timer (now tools/trager_profile.m) showed FactorList inside idealReduce (183 of 240 s)
  and then that the class was NOT TORSION at all -- heights doubling per step. The fix was a cheap certificate
  (N delta-bar != 0 at a further good prime), not faster arithmetic. Instrument before optimising.
- Weak Popov forms are not unique: a native kernel replacing a reduction loop must replay the reference's pivot
  choice (first clashing pair in Subsets order) to give identical results; Hermite forms are unique, so there
  only the canonical shape matters.
- `_gr_ctx_init_nf_from_ref` contexts still free the nf on `gr_ctx_clear` (FLINT 3.6): use `gr_ctx_init_nf` and a
  separate `nf_t` with the same mu for conversions.
- A gcd over a number field of high degree: never via xgcd cofactors (they dwarf the gcd), and not via the Euclidean
  remainder sequence either (worse: 7 s -> 118 s on an S4 tower). Use the certified modular engine
  (`fb_field_mpoly_gcd`, needs theta scaled to an algebraic integer).
- Three of my hand-computed expected strings in test_flint_polymat.c were wrong and the kernel right (a GF(5)
  Hermite form, a det-1 Popov reduction, the {H, den} result shape). When an expectation fails, re-derive it before
  touching the code; prefer invariant checks (same module, adj.M = det I) plus the reference implementation over
  hand-computed literals.
- Every unit suite inherits `alarm(120)` from test_utils.h; a nightly suite that runs minutes must `alarm(0)` and
  line-buffer stdout, or it dies with SIGALRM and an empty log (`| tail` then hides the exit code).
- 2026-10-30 (DDI stress review): user: PossibleZeroQ must be robust enough that verification needs no numeric fallback; a PZQ failure on a correct answer means improve PossibleZeroQ. Rule: no numeric acceptance paths (spotCheck/numericZeroQ/branchUnit sampling); numerics only to triage.
- 2026-10-30: I made PossibleZeroQ re-test real samples lying on a branch cut off-axis, treating cut points as measure-zero noise. Wrong under the user's 'valid for all complex x' standard: principal values on cuts count, and dsolve_tests caught a branch-wrong DSolve answer it let through. Rule: never discount cut points in a zero test; a PZQ False on a branchy answer means fix the answer's branches.

## 2026-11-02 — a green local ctest proved nothing (NDEBUG), and Linux CI was the only real gate
- The in-source `tests/` tree was configured `CMAKE_BUILD_TYPE=Release`; `-DNDEBUG` compiled out the
  `assert()` inside `assert_eval_eq`, so failed checks printed FAIL and exited 0. I shipped v0.6142 with two
  wrong expected strings on that basis, and a dozen older stale pins were hidden the same way.
- Rule: verify test changes in `tests/build` (CI's configuration), or grep the run's output for `^FAIL` —
  never trust the pass count alone. (Now also enforced: CMake strips NDEBUG, helpers abort().)
- Rule: a Linux-only numeric drift in double-double / compensated kernels is FP contraction first
  (GNU-mode `-ffp-contract=fast` + an FMA-capable target), libm second. Reproduce with
  `-march=haswell -ffp-contract=fast` before hypothesising about glibc.
- Rule: an intermittent wrong answer or hang that varies run to run is memory first — run it under
  `MallocPreScribble=1 MallocScribble=1` (deterministic) and an ASan build of the one suite.

## 2026-11-03 — The next 1000 of Nasser's corpus (§2.2.56–§2.2.65, problems 5501–6500, v0.6148–v0.6157)
- **I ran `git reset --hard` with uncommitted edits in the tree** (the converter fixes, my todo
  section) to re-sequence integrated commits with per-commit version bumps. Both were silently
  discarded; I rebuilt them from the transcript and proved the converter by regenerating the ten
  corpora byte-identically. Rule: bump at cherry-pick time, or commit pending edits first;
  `git status --short | grep -v '^??'` must be empty before any `reset --hard`.
- **A FAIL hid inside a gate's count.** §2.2.1-71 (`y' == 2 Sqrt[y], y[a] == b`) returned the wrong
  root on main and the gate (baseline 2 non-PASS) stayed green. Rule: grep every corpus TSV for
  `^F` at the start of a campaign; a FAIL is a wrong answer, never part of a baseline.
- **An IVP branch must hold at its initial point.** A fixed sampling grid sees a partial-domain branch
  as a mixed profile and keeps it; the decisive samples are x0 ± h, after the parameters are
  instantiated (so a symbolic x0 and the body share values).
- **A nested DSolve skips the linear normaliser** (depth > 1 is assumed canonical), so a method that
  builds a transformed equation must hand it over denominator-cleared, or Euler never sees
  `Y'' + a/t^2 Y`. And a recogniser gated to top level (SpecialFunctionForm's Liouville pre-pass)
  needs an explicit exemption for each mu-safe caller (VoP, now ChangeOfVariable).
- **My own debug line captured an `else`.** Inserting `if (getenv(..)) fprintf(..);` between an
  `if {...}` and its `else if` made the solve run only WITHOUT the debug flag — I chased a phantom
  for three builds. Put instrumentation before the `if`, or in its own block.
- **A between-iterations deadline is not a budget.** Kovacic's 5 s deadline was checked only between
  combination-loop steps, so one Solve/Integrate/zero test ran 12 s or forever and starved every
  method behind it. Bound each long evaluator call by the remaining budget (TimeConstrained clamps
  nested budgets), and profile with stage timestamps: `sample` truncates deep stacks and showed no
  DSolve frame at all.
- **A counter raised around a speculative call must be registered for unwind** — `g_integrate_quiet`
  was not, so one aborted quadrature silenced `Integrate::nonelem` for the rest of the session.
  Grep for every `x++; ... x--;` bracket around an evaluator call when adding a TimeConstrained.
- **Probe-variable capture, again**: `r = Get["...2264.m"]` hit $RecursionLimit because a record
  contains the symbol `r`. Every probe assignment uses a `$` name.
- **Converter**: three upstream spellings broke records silently or made a whole file unloadable —
  `\operatorname{a2}\csc` (parameter glued to a head), `x\operatorname{LegendreP}` (syntax error),
  a nested arbitrary function's placeholder and a `Sqrt[` head inside `f(..)` being re-shredded.
  Always load every new corpus file (`$r = Get[..]`) and diff the converter old-vs-new over ALL
  cached pages before regenerating.

## MathieuS (v0.6166, 2026-11-04)
- **Never `git stash` while a background build/test job runs**: it swaps the sources out from
  under the compiler for that window, so the run's result no longer certifies the tree. Run
  read-only "does the gate catch the old code" checks in a worktree, or after the job ends.
- **Precision literals with an exponent**: `1.*^-3`30` is not Mathilda syntax; write
  `N[1/1000, 30]` in tests.
- **A representative choice that "doesn't matter" for one function can flip the sign of its
  sibling** (nu vs -nu: ce invariant, se odd). Check every consumer of a shared plan's
  conventions when adding a new head over it.
- **A user-supplied reference definition is the spec** (Experimental`FeynCalc`DiracTr,
  2026-11-05): when the user hands over a `.m` definition to implement natively, match it
  exactly (SameQ, term order included) and test it against that definition. Do not ask
  semantics questions; the user rejected one.
- **Native kernels never call the evaluator**: build the canonical tree directly, share
  subnodes by refcount, and stamp it with `eval_mark_fixed_point(_like)`. Then profile
  with `sample`: `Set` walking a huge rhs (`eval_mentions_any`) cost as much as the
  kernel itself.

## Adamchik–Marichev completion (2026-11-05)
- **New Integrate methods are written in `.m`** (user instruction): the mathematics goes in
  `src/internal/*.m`, and `integrate.c` only gets the lazy-load stage wiring.

## 2026-11-09 — G&R corpus: no external CAS in the pipeline
- Correction: I forked the Mathar external-CAS oracle scripts for G&R.
  User: Mathilda should run .m files; drop the external CAS entirely.
- Rule: verification tooling = checked-in .m scripts run by ./Mathilda -file (Python only as
  a driver). Mathilda NIntegrate is the oracle; its failures are Mathilda bugs to log, not a
  reason to reach for another CAS. Ask before building on a prior project's tooling pattern
  that depends on an external CAS.

## 2026-11-10 — G&R: an incorrect book formula is corrected from first principles or removed
- Correction (user): "If a G&R integral is incorrect, then it should either be corrected from first principals, or removed from the corpus."
- Trigger: the GRTable returned G&R 2.621.1 (Int 1/Sqrt[Sin[2 a x]]), valid only on part of a > 0; the oracle had passed it at sample points inside the valid region.
- Rule: check the BOOK's value under exactly the corpus runner's checks (book corpus, tools/gr/build_corpus.py --book); any failure -> SKIP-BOOK-WRONG (out of corpus and table) until a first-principles correction is derived and verified here.
- Follow-up (corrected 2026-11-28): 2.621.1 was NOT a false alarm.  The 60-digit central-difference check passed it only because it sampled x = 0.31, 0.77, 1.43, all inside (0, Pi/2); the book's half-angle amplitude is wrong on (Pi, 3 Pi/2), where Sin[2 x] > 0 again (D[F] - f = -2.47 at x = 7/2).  A check that passes on the points it samples proves nothing about the components it does not sample.
- Rule: a derivative check of an antiderivative samples EVERY real component of the integrand's real domain -- both signs of x, several periods -- and skips only points where the integrand is not real (IntegralTableCheck`RealLineQ).  Run it over the whole table before trusting the table (tools/gr/branchaudit.py: 102 GR records and ~20 CRC rules failed it).

## 2026-11-10 — G&R table: convention, placement, and four soundness traps
- Correction (user): "In Mathilda Integrate[1/x, x] should be Log[x], not Log[Abs[x]]. All G&R formulae should be updated to reflect this convention." -> tools/gr/logconv.py rewrites indefinite records Log[Abs[u]] -> Log[u] (integrand and value); re-baseline records whose integrand changed (Integrate closed 5 of 7).
- Correction (user): "the GR table should be ran last in the cascade." A reference table is the fallback after every algorithm, in both cascades; do not move it earlier to dodge a slow stage's budget.
- Trap: a power slot has several roots (a^4 -> +-a, +-I a) and book conditions (a^2 > b^2) cannot pick one; a symbolic answer has no numeric self-check, so the first Solve root was a sign-flipped wrong answer (19 records). Order solutions principal-first and prefer the most principal across sibling records.
- Trap: a ConditionalExpression whose open condition is a sibling's case split (parity, p^2 <= 1 under p^2 >= 1) is a useless answer; decline it in the automatic cascade.
- Trap: generated records must not share the engine's context. A Do iterator is not renamed like a Module local, so {s, sols} met G&R 17.13.30's parameter s, recursed to $RecursionLimit, and the unwinding left the engine's Module half evaluated (an unbound local returned as the answer).
- Trap: the book's CONDITIONS can be too weak even when the formula verifies at its two oracle points (3.197.7: Re mu > 0 for mu > 1/2). Audit conditions by sampling the stated domain (tools/gr/condaudit.py) before serving symbolic answers.
- Trap: a unit suite that does not load init.m tests a non-production cascade; with the table last, it supplied an antiderivative the production cascade gets elsewhere. Load init.m (test_load_init_m) in Integrate suites.

## 2026-11-11 — PDE corpus: day-one wrong answers, and what let them ship
- Trap: a method that classifies by reading the coefficients of the terms it NAMES (u_tt, u_xx, u_x, u) without checking that the residual has nothing ELSE accepts any extra term silently: d'Alembert and the heat kernel solved forced and u_xxxx equations as homogeneous. Rule: after reading coefficients, rebuild the model operator and require residual - model == 0.
- Trap: a verifier that rebuilds the answer with test data (f = Cos, g = Sin) or checks only the kernel never sees the user's equation, so it cannot catch a misclassification. Verify against the actual PDE and every condition.
- Trap: substituting into an unevaluated Integrate[g(W), W] makes the integration variable an expression (Integrate[.., x + y[x]]). Use a definite Inactive[Integrate][g(K), {K, 1, s}] over a SYMBOL dummy; D's Leibniz rule handles that, not an indexed K[1] (yet).
- Trap (again, see 2026-11-10): Do iterators are not renamed; a corpus record spelling r (Black-Scholes) recursed forever under Do[.., {r, recs}]. Prefix every iterator in corpus-driving .m scripts.
- Pattern: a corpus whose FAIL count is gated separately from non-PASS finds wrong answers on day one (11 here); the ODE gate lumps them together and its prelude accepts implicit answers unverified.

## 2026-11-11: sample a "hung" process before theorising (dsolve_tests t_m26, v0.6504)
- Two sessions spent hours on a "heap/timing heisenbug" with theories about TimeConstrained
  async-defer, the context stack, and re-entry guards. One `sample PID 5` of a live hung
  process settled it in a minute: 93% of samples were in eval_dep_forget, an O(n^2) scan
  whose n depends on earlier tests. "Vanishes when I add printf" plus "needs load" also
  fits a superlinear cost close to the alarm, not only memory corruption.
- Rule: for any hang or timeout, take a profile of the live process (macOS `sample`, Linux
  `perf top -p`) and read the top-of-stack histogram BEFORE forming a hypothesis. A deep
  stack truncates the call-graph root; the histogram is still exact.

## 2026-11-12 — Bronstein: a false "not elementary" from an unresolved package name
- Trap: inside `Bronstein`Private`` the unqualified public name `TragerIntegrateCurve` did not
  resolve: `Trager`` was not on the package's `$ContextPath`, only `Trager`Private``. The parser
  created a new, undefined `Bronstein`Private`TragerIntegrateCurve`, so the call stayed
  unevaluated. `r["Algebraic"]` of that unevaluated call "contained x", and the stage issued
  a NonElementary certificate for four integrands that are elementary by construction.
  The random-derivative property test caught it, not a hand-picked example.
- Rule: a certificate (or any "no") must come from a RECOGNISED positive answer: a
  `{"not elementary", _}` list, `ElementaryIntegralQ` False, `LogReducible` False, an
  inconsistent linear system. Validate the shape of every result a certificate is read
  from (an Association with the expected keys, a polynomial in the expected variables).
  Treat an unexpected shape as Internal (a decline). Never treat "not of the good form" as "proved bad".
- Rule: in a `.m` package, qualify every public name of another package (`Risch`...`,
  `Trager`...`), or put that package's context on the path. Add a suite assertion that
  no capitalised short name lands in the private context: that is the signature of an
  unresolved call.

## 2026-11-12 — Bronstein: a verified answer, then an unverified presentation (10 wrong answers)
- Trap: `brIntegrateBody` checked `antiderivativeQ` and then returned Trager's
  `presentable[f, F, x]`, whose fast path returns `realForm[F]` UNVERIFIED. realForm
  normalised `Log[2 + 2x]` to `Log[1 + x]`. That drops a constant, which is harmless at
  top level but wrong inside `(...)^(1/4)`. 10 of 600 stress cases (radicands with
  `Log[c x + c]`) returned wrong antiderivatives through v0.6518–v0.6519.
- Rule: verification must apply to the exact expression returned. Any presentation,
  simplification or real-form step after the check is either re-verified (falling
  back to the verified form) or done before the check.
- Found by `tools/bronstein_stress` (random derivatives, the PZQ check). Neither the
  hand-picked suites nor the random-derivative unit property (seed 91) had a
  `Log[c x + c]` radicand. Generators need constant factors inside kernels.

## 2026-11-13/14 — Issue #132 (G&R corpus): the general rules behind 46 wrong Integrate results
- Trap: `Coefficient[e, v, k]` for k = 0..2 silently DROPS every other term. DiffUnderInt
  read `-2 nu x^2 - mu x^4` as a Gaussian, `-a/x^2 - mu x^2` as `-mu x^2`, and Apart's
  `c (p^2 + x^2)^2` denominator as a quadratic base; the answers were Taylor polynomials
  or different integrals that still "verified" (the check compared against the same
  wrong inner J). Rule: every Coefficient-based reader first proves the shape
  (`PolynomialQ` + `Exponent <= d`), and splits a v-free cofactor off a denominator
  before reading its base.
- Trap: classifying at ONE representative point of an assumed region (residue
  half-planes, closure of a Fourier integral) is valid only if the classified signs
  are constant on the region. A real parameter whose sign the assumptions leave open
  (`Element[xi, Reals]`, `a != 0`) crosses the boundary; FindInstance's "simple" point
  (a = b = 1) sits exactly where poles coincide. Rule: split by the sign orthants of
  sign-free real parameters (Piecewise, boundary integrated on its own or excluded by
  ConditionalExpression); move a FindInstance point to a generic nearby one; decline
  for a parameter the assumptions never mention.
- Trap: a Piecewise built from the arms a stage could prove has an implicit default of
  0, which is a value. `Piecewise[{{G12, q < 1}, {G21, q > 1}}]` was 0 at q = 1.
  Rule: every Piecewise a stage returns must cover the region: integrate the boundary
  integrand separately, or exclude it with ConditionalExpression.
- Trap: substitution is not a limit on a branch cut. `-Infinity - I` is `-Infinity`,
  so `Ei[g]` at an infinite end, `ArcTan[u, v]` at `v = 0`, `Log[g]` where a real g
  changes sign all lose the side. Rule: one-sided limits at a cut take the branch of
  the approach side (Limit layer `layer_branch_cut_side`); Newton-Leibniz splits at
  every cut crossing of F (zeros of v, of Im g, of a real Log argument) and evaluates
  F there by one-sided limits.
- Trap: differentiation under the integral sign fails at a boundary point where the
  convergence is not uniform; the integral of the derivative AT the base point is then
  not the derivative's value there (`I'(0) = 0` vs `Pi/(a g^4)`). And a base point that
  passes a parameter's own bound can lie outside the coupled region (`a = 0` under
  `0 < xi < 2 a`). Rule: derivative bases are one-sided limits of J_j(p) (else confirmed
  by a quadrature at a generic interior point); a base must be in the closure of the
  region for every assumed point.
- Trap: in an internal `.m` file without a private context, a non-Module name (a `Do`
  iterator `g`) is the user's Global symbol; Do scopes dynamically, so an integrand with
  a parameter `g` recursed to $RecursionLimit. Rule: every iterator and temporary is a
  Module local (or the package runs in its own private context).
- Trap: a stage's numeric verification at samples that all lie on one sign interval of
  a radicand certifies a branch constant valid only there. Rule: verify at spread
  points too; an answer off by a LOCALLY CONSTANT factor (zero derivative, e.g.
  `Sqrt[x] Sqrt[x^2 - 1]/Sqrt[x^3 - x]`) is multiplied by it, which is valid on every
  interval.

## Bronstein completion campaign, Phases 0-1 (2026-11-14, v0.6545)

- **A new result kind in a list protocol: audit every consumer for "anything but
  failed is an answer".** Adding `{"implementation incomplete", reason}` beside
  `{"failed", reason}` silently turned it into an *answer* in two consumers that
  tested `!MatchQ[r, {"failed", ___}]` (KummerIntegrate, ParallelMixedTower's
  KernelSubstitution): PMT lost its `Sqrt[Log[x]]` certificate because Trager's
  new list was thrown as the result. Rule: before adding a status, grep every
  `"failed"` pattern and every `Switch`/`Which` on the list head across `src/` and
  `tools/`, and translate the new kind at the protocol boundary of a method that
  keeps its own convention (PMT maps it back to `"failed"`).
- **Retry predicates must cover every non-proof class.** Code that tries another
  construction only on `"Decline"` stops trying when a site is reclassified to a
  finer class; use one predicate (`tragerRetryableQ`) for "proves nothing".
- **A solver NULL is a proof only if the solver actually ran.** `rde_base` was
  handed `I E^x` (a lower monomial in SURFACE form) because the "free of the tower
  variables" test looked for the symbol `t0`; it could not form its polynomial
  equation, and its NULL was read as "no solution" -- a certificate by accident.
  Test membership in the tower variables after `rt_subst_kernels`, and run every
  "no solution" inside a certification scope (`rde_cert_begin/end`), propagating
  an inner mark to the enclosing scope.
- **`False` must never mean "could not decide".** The structure-theorem builtins
  returned `False` on a decode error or a `SolveAlways` give-up, and the caller
  read `False` as "new monomial", a premise of certificates. Tri-state (`$Failed`).

## 2026-11-14 — Bronstein Phase 3 part 1

- **User correction: new theory goes in LaTeX.** Any new theory or extension of Bronstein's
  algorithm goes into `docs/notes/bronstein_extensions.tex` (theorem/proof environments,
  compiled with `latexmk -pdf` before committing), not Markdown. The Markdown note was
  migrated and deleted.
- **"Value-preserving" log expansions are not.** `Log[a b] -> Log a + Log b` and
  `Log[b^p] -> p Log b` change the *integrand* off a region, so an antiderivative of the
  expanded form is not one of the original (`Int Log[x^2]/x` came back `Log[x]^2`). A
  rewrite of the integrand that is only derivative-preserving needs its answer checked
  against the ORIGINAL integrand, or the branch difference carried as a locally constant
  `kappa` (E6a).
- **A short-circuit that skips a stage also skips that stage's rewrites.** Routing
  radical-free integrands straight to the transcendental integrator bypassed the tower, and
  the tower is where `E^(x + Log[x]/2)` becomes a radical. Before short-circuiting, check
  what the skipped stage normalises.
- **Adversarial review of a new proof pays for itself.** The E3 review (an agent given only the
  note, the code and the papers) found a false certificate in the first version within one run:
  a specialisation moved a residue place onto the frame point theta = a, the divisor lost a place,
  and two mod-p "orders" disagreed for a divisor of nonzero degree. Rule: a specialisation must
  keep EVERY polynomial of the frame at its degree (not just the theta-model's), and assert the
  invariant the theorem needs (deg delta = 0) right before the step that turns it into a
  certificate, so a mismatch is Internal, never a verdict.
- **A numeric witness for "this region exists" must sample an OPEN set.** E6d v0.6549 sampled
  real points to find where a locally constant sign takes a value; Sqrt[x + 1] Sqrt[1/(x + 1)] is
  -1 only ON the cut x < -1, so the witness certified a region that does not exist (false
  certificate, caught by review). Rule: a sample point counts only if it is off every branch cut
  of the expression (radicands off (-oo, 0]) and the value is stable under small perturbations.
- **`FreeQ[e, _Symbol]` is not "e is a constant".** `I` is `Complex[0, 1]` whose head is the
  symbol `Complex`, so `FreeQ[I, _Symbol]` is False; a Gaussian constant was read as a non-constant,
  a Galois-weight shortcut fired, and false certificates shipped in v0.6551 (caught by review). Use
  `NumericQ` (or freeness of the actual variables) for constancy; when a constant field grows,
  grep every "is constant" test.
- **Adversarial review per implementation, at scale, finds what self-testing does not.** Three
  agents (~2200 probes) found false certificates in ALL THREE integrators -- one introduced by this
  session's own Q(i) work (a trace "down to Q" that was down to Q(i)). Rule: after every constant-field
  or certificate-path change, run a review that generates elementary-by-construction integrands
  (`Together[D[F, x]]`) in volume; a single hand-picked battery is not enough.
- **A certificate guard must not change the inner computation.** Confirming PMT certificates inside
  its own recursion turned a genuine inner certificate into a failure (the outer Check sees the
  confirmers' messages, and a helper silently relied on `Gather[list, test]`, which is unimplemented).
  Bisect a regression by file variant (wrapper only / fix only) -- it took one step.
- **The nested-Return pitfall bit again (Phase 4.3).** `Return[...]` inside an inner `Module` (or
  `With`) in a .m function only leaves that inner scope; the function then fell through to its
  generic return and dropped the residue field's "I" key -- a false certificate on Sqrt[Tan[x]].
  Rule: never `Return` from a nested scope; compute into outer locals and return at the end, or use
  `Return[..., Module]` from the outermost Module only. A battery that re-runs the previous phase's
  examples caught it before release.

## 2026-11-14: a version bump chained after a failing `git fetch --tags`
- In this repo `git fetch --tags origin` exits 1 (remote v0.237 would clobber the local tag). Bump commands of the form
  `git fetch --tags && sed ... version.h && ...; git add; git commit` skipped the sed and still committed, so v0.6558 and
  v0.6559 carry 0.6557. A heredoc commit that failed was followed by `git tag && git push` on the next line, which put
  v0.6560 on the old commit. Fixed forward as v0.6561; no tag moved.
- Rule: check free tags with `git ls-remote --tags`; bump as its own step; read the header and `$VersionNumber` back;
  tag only after `git log -1` shows the commit, in a separate call.
- Related: a binary older than its source after `git checkout` (make missed the timestamp) let a reverted change keep
  running for an hour. After any checkout of a C file, `touch` it and check `ls -l file.c file.o`.

## 2026-11-14: a renamed field generator gave a false certificate
- tragerOrbitLogTerms built K = fieldNF[Z, q, None] with gamma = Z, and code below it relies on the generator being Z.
  Passing a fresh symbol to the new fieldOfRoot made (1 + I) Sqrt[x]/(x^2 + I) "not elementary" over Q(i), and only the
  paper corpus (E41-4) caught it. Rule: when replacing a field constructor, keep the generator symbol the caller used,
  and run the paper corpus (certificate paths) before the unit suites.

## 2026-11-14: a partial checkout plus an all-or-nothing `git apply`
- To compare against HEAD I saved `git diff` to a patch, ran `git checkout src/internal` (part of the diff), then
  `git apply patch`. `git apply` is atomic and refused the WHOLE patch, because the docs and tests in it had not been
  reverted. The uncommitted `.m` work was briefly gone from the tree. Recovered with `git apply --include='src/internal/*'`.
- Rule: to compare against HEAD, use a scratch worktree (`git worktree add`), or revert and restore the same path set
  (`git apply --include=<the same paths>`). Check `git diff --stat` right after restoring.

## 2026-11-15 — batch E: comparing against HEAD with uncommitted work
- I ran `git stash` to test HEAD behaviour mid-batch and stashed three uncommitted fixes (recovered at once with `git stash pop`).
- Rule: to compare one change against HEAD, save `git diff <file>` to a patch, `git checkout <file>`, rebuild, test, `git apply` the patch, rebuild, and check timestamps. Never stash the whole tree mid-task.
- .m pitfall hit twice this batch: a bare `Return[x]` inside `With`/`If` returns from the `With`, not the `Module`. Write `Return[x, Module]`.

## 2026-11-16: 22/7 == Pi was True (equality soundness review, v0.6584)
- A numeric zero test must not read "the residual never shrank" as "zero". At a rung whose value honours its precision, a steady residual is either a genuine value or a cancellation deeper than that rung. Keep climbing and let the TOP rung decide. A plateau that only lower rungs agree on is no evidence (the |x| ~ 60 Tanh identities need about 400 bits).
- A shrink measured from the MACHINE residual is no evidence of a zero either: a constant within 2^-53 of zero reads rounding noise at machine precision, then "shrinks" to its true value. Gate early exits on the floor of the rung that observed the shrink.
- Two heads that must be complements (Equal/Unequal) must read ONE pair verdict. Two copies drifted: only Equal ran the zero-test override, so both 22/7 == Pi and 22/7 != Pi were True.
- A double of a SUM has no relative accuracy, and against an exact 0 any nonzero double looks "clearly" separated. Measure resolution against the operands' structural (L1) magnitude, never |value|.
- When a defensive tightening breaks a suite (the zt_resolve rung-floor change broke Bronstein torsion verification), bisect the edits with debug logging on each changed branch. Don't revert the whole change. A scratch-worktree baseline of HEAD plus the foreign uncommitted edits separated my regressions from pre-existing failures.

## 2026-11-17 — Parameters are constants of the derivation: never SolveAlways variables for C-valued unknowns (v0.6590 false certificate)

- **What happened.** To stop the Risch ansatz solving for a user's parameter (`a -> 0`, review F1), v0.6589 made the parameters `SolveAlways` *variables*, copying the v0.6586 fix in `risch_structure.c`. That copy was wrong. In the structure theorem the multipliers are rational NUMBERS, so "valid for every a" is the right demand. In an ansatz the unknowns (residues, log coefficients, the fold's c_k) live in the constant field C = Q(a), and may depend on a (`c = a` beside `a Log[1 + u]`). With a as a variable, `{}` only meant "no a-independent solution", and v0.6590's new certificate read it as a proof: a false "not elementary".
- **Rule.** Before choosing how to treat a parameter, ask which field the unknowns live in. If they are numbers in Q, the parameters are variables (the identity must hold for all values). If they are constants in C, solve the linear system over Q(params): `CoefficientList` in the tower variables, then `Solve` for the unknowns only. `{}` then means generically inconsistent, which is the E4.4 semantics.
- **How it was caught.** A seeded *parametric* false-certificate hunt: random elementary towers containing a and b, differentiated, must never come back False. The non-parametric hunt passed. Every new certificate needs a hunt over each constant-field kind it accepts (Q, Q(i), Q(params)).

## 2026-11-17 — Name the unknowns; never infer the parameters from a chosen expression (5 false certificates at v0.6591)

- **What happened.** v0.6591's `rt_solve_always_params(eqn, vars, src)` found the parameters by scanning `src`, an expression the call site chose (the integrand in tower form, or the lower integral `Rs`), and treated every other symbol as an unknown. A parameter that appears only inside a tower *kernel* is in neither: `Log[a + u]/u` is `rmR0/u` in tower form, but `t' = 1/(a + u)`. So `a` was solved for again (the F1 class), and a seeded hunt found 5 false certificates in 1200 elementary exponential towers with parameters.
- **Rule.** A solver for an ansatz takes its unknowns as an explicit list (`rt_solve_ansatz(eqn, vars, unknowns)`). The caller generated those symbols, so it knows them; anything else is a constant. Any "infer the complement" design has a blind spot wherever the information lives in a side structure: here the tower's derivation coefficients.
- **Second lesson, the same session.** A substitution map that spans a whole structure (`T->subrules`, all tower levels) applied at one level imports objects that do not belong to that level's field: a higher monomial `t_j` passed for a lower-field element. For a *decision* this breaks the proof; for an *integrator* whose answers are verified it is only a heuristic, and it found answers. So restrict it where certificates are issued (decide mode) and keep it where every output is checked.
- **How it was caught.** First the debug trace of the field decision showed a Q with no remainder that failed verification (an unverified Q is a symptom, not a verdict). Then an A/B hunt against a scratch-worktree build of the previous tag, per family, with a diff of per-case verdicts to tell lost answers from removed false certificates.

## 2026-11-17 — A fallback that changes the answer's FORM needs every verifier on the path to accept that form (F7)

- **What happened.** The RootSum log part (F7) was produced correctly within minutes, yet the integrator still declined. Three separate self-checks on the path (`rt_verify_antideriv`, the Hermite/LRT tower check, the recursive-tower check) decide the residual by `Together`/`Simplify`, and no rational normalisation zeroes `D[RootSum[Q, z Log[S]]] - f`. Each one silently dropped the correct answer, and the 27 s were then spent in a later stage (Cherry) that could never succeed.
- **Rule.** When a change introduces a new answer form, trace every verifier between the producer and the caller (grep for the `Together ... rt_is_zero` idiom) and route them through one helper (`rt_residual_zero`). Also look for cosmetic post-passes that reach inside held bodies (`Log[a_] :> Log[Together[a]]` inside `Function`).
- **Also.** LogToReal returned `0` on complex pairs: an empty or zero result from a conversion of a nonempty input is a failure, never an answer. And the decision procedure paid for stages whose outputs can never be its evidence (Cherry's special functions): skip them by construction, not by budget.

## 2026-11-17 — Numeric-tower review: Mathilda is fixed precision by design

- **What happened.** The numeric review flagged the absence of significance arithmetic (as the reference uses) (no error propagation; `(1+10^-30) - 1.0`40` keeps Precision 40) as defect D1 and planned an architectural phase to add it. The user corrected: Mathilda does not use significance arithmetic — a deliberate design choice.
- **Rule.** Before classifying a divergence from the reference as a bug, check whether it follows from a documented or stated design choice (fixed MPFR-width precision is one). "Faithful recreation" covers the architecture and core functions, not every numeric model. Cancellation/condition-number precision loss is expected behaviour under fixed precision; only bugs *within* the fixed-precision model (mis-computed Accuracy, wrong Overflow/Underflow, parser accepting nan) are defects.

## 2026-11-17 — Removing a "dependent, undecided" guard exposes the code behind it; hunt with the guard gone (F9)

- **What happened.** F9 made `RationalSpan` decide independence over `Q(Sqrt[2])`. That removed the `T->dependent` demotion that had kept two-exponential towers like `{E^u, E^(Sqrt[2] u)}` undecided, and the false-certificate hunt immediately found false certificates there. One came from the new span code itself (an unreduced rational read as irrational). The other came from the base RDE, whose no-cancellation loop could not rationalise `2 + Sqrt[2]` and called the failure a theorem. That one was already live at v0.6593 on the merged-exponent spelling.
- **Rule.** A fix that turns UNKNOWN into a decision upstream must be followed by a hunt over exactly the inputs that the old UNKNOWN shielded. A "no" computed by arithmetic whose zero test is only as good as its normaliser (algebraic constants, Together) is not authoritative. Mark it uncertain unless the normaliser is canonical for that field.

- **Same session, a third lesson.** Moving a decide-mode computation *into* the integrator's hot path (the F6 gate) multiplied the exposure of a pre-existing bug: flags bracketing a sub-solve (`g_rt_decide_mode`, re-entry guards) stay set after a `TimeConstrained` longjmp. It showed only as an order-dependent drop in True counts, with the family run alone unchanged. Register every such flag with `tc_register_unwind_counter`, and when a hunt's counts differ between a batched run and a per-family run, suspect leaked global state before suspecting the algorithm.
- **And a fourth, about my own checks.** v0.6593 shipped a regression (`integrate_gr132_1_tests` SIGALRM, 5 s → 100+ s on a trig definite integral) because my failure grep was `\*\*\*Failed|Timeout`, and ctest prints a signal death as `SIGALRM***Exception`. Read ctest's own `The following tests FAILED:` block, or `tests passed, N failed`, never a hand-rolled grep. And a guard justified by one wrong output must state the algorithm's real precondition (for Rioboo's LogToReal, conjugation-closed residues), not a syntactic proxy (any `Complex`).

## 2026-11-17 — A string-built rule whose right-hand side names the PATTERN, not its variable (F8)

- **What happened.** F8's new hypertangent RDE boxes were reached and every one declined. The coefficient `b` printed as `1 + Tan[u_]^2`. In `risch_tower.c` the tower rewrote `D[Tan[u]] = Sec[u]^2` with `Sec[rmTA_]^2 -> 1 + Tan[rmTA_]^2`. The right-hand side contains the pattern `rmTA_` = `Pattern[rmTA, Blank[]]`, and the binding substitutes the symbol inside it, giving `Tan[Pattern[u, Blank[]]]`. That is a foreign kernel no tower variable matches, so every exponential of a tangent argument had carried it in its Dcoef, silently, since the rule was written.
- **Rule.** In a string-built rule, the right-hand side names the variable (`x`), never the pattern (`x_`). Use `:>` and a private-context name, as the string-built-rules memory says. When a tower coefficient prints a kernel form (`Tan[...]`) where a tower variable is expected, dump `FullForm` (via `ToString[FullForm[...]]`; an unevaluated `FullForm` prints as its argument) before reasoning about the algorithm.
- **Same session.** (1) My test script called `Integrate\`ElementaryIntegralQ`, a symbol that does not exist (the builtin is `Risch\`ElementaryIntegralQ`), and I read "unevaluated" as "undecided". Check a known-True case first, so that a wrong name shows as a wrong True. (2) `git stash pop` conflicted and kept the stash. My following `git stash drop stash@{0}` then dropped the F8 work-in-progress, not the stale stash I meant. Nothing was lost, because the pop had applied every file but one and left that one in conflict markers. After a pop, run `git stash list` before any drop. (3) The Gaussian fix: the parametric log-derivative factored over Q even when f carried I. A released false `"NoSolution"` (`Risch\`RischDECertified[2 I/(1 + x^2), ...]`) had survived every hunt because the hunts never put I into a cancellation coefficient. A candidate-generator argument ("z is built from the factors of the denominators") is only as complete as the field the factorisation runs over.

## 2026-11-17: restore a regressed behaviour narrowly, at the exact edge the regressing commit moved

Fixing PossibleZeroQ after v0.6598 (asinh-1-2), I tried three broad rules in a row: re-draw on any
extended-range value, climb one rung, climb the whole ladder. Each broke a tested constant
(`x Pi/3^700`, `10^500 (Pi + 10^-30) - 10^500 Pi`, `Exp[-10^4] - Exp[-10^4 - 10^-20]`). The fix
that held reproduces exactly what the regressing commit changed: S3 turned complex `Overflow[]`
into extended-range values, so only complex extended values at a sample point are re-drawn.
- Rule: before writing a fix for a regression, name the precise input class whose behaviour the
  bisected commit changed, and restore only that class. A broader principle touches behaviour
  that was never broken, and its own test suite has already tuned that behaviour.
- Rule: run the subsystem's unit suite (`zero_test_tests` here) after each variant, before the
  full tier.

## 2026-11-18 — Campaign steps 0-1: measure what blocks, and accept every form an engine can return

- **What happened.**
  1. **The frequency table misled.** The first mark-frequency table counted every
     uncertainty mark raised during a hunt. The dominant one, "LimitedIntegrate: lower
     integral undecided" (2,400 hits), mostly fired during the integration pass that runs
     *before* the decision, in cases the decision then settled. Counting only marks of
     cases that ended undecided changed the priorities completely. It also exposed the
     real blocker: logs written in tower variables that no check could see.
  2. **An engine answered in more than one form.** After a TimeConstrained abort, the
     lower integrator answered with the same conjugate log pair as `16 ArcTanh[1 - 2 I x]`
     instead of `-16 I ArcTan[I + 2 x]`. My new ArcTan-to-log conversion handled only
     ArcTan, so a proof that held in a fresh kernel failed inside the test binary.
  3. **A script truncated a source file.** A Python one-liner,
     `open(P,'w').write(open(P).read())`, emptied `integrate_risch_rde.c`, because the
     write-mode open truncates before the read. It was restored from HEAD and the edits
     re-applied.
- **Rule.**
  1. Prioritise uncertainty by the marks of cases that *end* undecided
     (`blk_*.m` + `blocking.py`), not by raw counts.
  2. When a proof consumes another engine's output, normalise every form that engine can
     emit (ArcTan *and* ArcTanh, Log of a monic *and* a scaled argument), and test it after
     a TimeConstrained abort too, since state changes which route answers.
  3. In edit scripts, read the file once into a variable, assert its length, and write
     with `with open(P, 'w')` only at the end.

## 2026-11-18: measure a campaign step against the released tag, and prove its new branch fires

Step 2b (Risch: fold a reducible log with a non-constant coefficient by a named constant)
was credited with Qa 118 -> 120 and Exp 119 -> 120. Both baselines were from an earlier
development build; the v0.6607 tag already scored 120. An instrumented run then showed
the new branch reached 24 times and solving 0 times -- dead code, reverted.

- The "before" number of a step comes from the previous TAG's binary (scratch worktree),
  never from a number remembered from mid-development.
- A new decision branch gets a one-off env-guarded trace (hit / succeeded counts) over the
  hunts before release; a branch with zero successes is not a feature.

## 2026-11-19: the user's name and API shape for a new head are authoritative

Asked to implement a Bag-style accumulator "as LinkedList", I planned a Bag
companion-function vocabulary (Bag / StuffBag / BagPart / BagLength). The user wanted a
public `LinkedList` head, and then, as the design developed, one that *overloads the
existing list heads* (Part, Length, AppendTo, Delete, ...) with List-closure (a head that
returns a List for a List returns a LinkedList for a LinkedList).

- A feature cited as inspiration in a request is a *description of the behaviour*,
  not a mandate for its names. Confirm the public name and the API style (companion
  functions vs overloads vs method calls) before planning around either.
- Ask the API-shape question first; storage and compilation questions only make sense
  once the surface is fixed.

## 2026-11-21 — Implementing EVAL_CHANGE_PROPOSAL (scoping summaries, v0.6653–57)

- **Check a prototype's invariants against its own measurements.** The prototype
  compared an 8-bit epoch modulo 256 and bumped it on every binder registration, and the
  proposal itself counted 294 registrations in the case it benchmarked. So the measured
  gains came from a build that could trust stale summaries. A cheap fix (16-bit epoch,
  bump only when a current summary has already seen the name) made the bumps rare.
- **"Skipping only drops visits that return the node unchanged" must be checked
  against every side duty of the walk.** `rb_rec` also alpha-renames binding scopes
  that contain no pattern variable, so a pattern-variable-only mask changed the output.
  The SCOPE bit restored exactness. Pin such a case in a probe before optimising.
- **Frozenness belongs to the parent.** A body's own refcount is 1, because only its
  Function, Module or With node holds it, so `body->refcount >= 2` is never true for a
  stored function. Pass the shared parent's status down from the call site.
- **Diff modes must not skip the case they exist to catch.** Comparing only walks that
  made no renames hid exactly the dropped-rename bug. Compare rename counts as well.

## LinkedList "no conversion" means no all-elements array either (2026-11-22)

When the user asked for LinkedList support "using the linked lists directly, not
converting to a List", three parallel workers each still built an `Expr*` array
of every element (`ll_view`, `LLElems`, `ll_tensor_leaves`) to reuse the List
algorithms, calling it "not a List". The user ruled it is one: elements must be
read on demand from the slots (`ll_seq_view` over an `ll_copy` snapshot); only
raw machine buffers (`ll_gather` into double/int64) for raw kernels are allowed.
Rule: make the forbidden thing MEASURABLE before delegating (the materialisation
counter must count every helper that could be misused), and put the exact
boundary, with the cheap-looking loophole named, in the worker brief.

## Book update pass v0.507 -> v0.6664 (2026-11-22)

- **The book's NDJSON pipe drops stderr, so no message ever appears in a transcript**
  (true at v0.507 too). An example that must *show* a message uses
  `Check[expr, Last[$MessageList]]` or reads `$MessageList` inside
  `Block[{$MessageList = {}}, ...]` (it is not reset per pipe input); otherwise the
  caption says what the REPL prints. `%` is `Out[-1]` over the pipe: assign instead.
- **Parallel chapter agents need a scoped example builder.** `book/tools/build_examples.py
  <subpath>...` regenerates only those sessions; a bare run rewrites all 444 and races
  other writers. Snapshot `book/generated/` (git-ignored) before a full regeneration so
  the transcript diff can be reviewed per chapter.
- **Non-ASCII output in transcripts: map it in the listings style, never in the example.**
  pdflatex `listings` takes multi-byte UTF-8 through `literate={∀}{{$\forall$}}1`; an
  in-session "ascii[...]" helper put a visible junk pair in seven sessions. Keep the
  `mathildarepl` and `mathildacsrc` literate lists in sync.
- **Removing an input line from an example renumbers every later `\pair`** — script the
  renumbering (drop the pair, decrement N>k) and delete stale `generated/<f>/<n>.tex`.
- **Large book passes go faster triaged first, then fanned out by chapter file:** three
  read-only triage agents (version slices + headline deep dive) re-running all sessions
  against the old transcripts found ~20 falsified passages a changelog read alone misses.

## Kernel fix campaign from the book findings (2026-11-22, v0.6666-v0.6688)

- **Re-verify every "expected" before planning.** Of 28 book findings, 4 were not bugs
  (ReadString matched the expected behaviour; SeparablePolynomialDecomposition had been
  moved to FullSimplify on purpose; PolyGamma[2,1] stays by design; the slow proof was real
  elliptic work). Check git log -S for a "regression" before assigning it.
- **A worker's timing test can pass only under campaign load.** W6's interrupt test used a
  0.05 s TimeConstrained cut on a 20 ms read; with 7 parallel builds (load ~160) the read
  took longer and the cut fired, on idle main it did not. Size a cut against the IDLE
  duration (>= 10x margin), and run the union suites on main after integration.
- **Two workers touching the same header (loadmodule.h) conflict only in additions** — keep
  both sides; the helper's `--amend-only` mode bumps/tags a hand-resolved cherry-pick.

## 2026-11-26: an "easy" filter is only as current as the build that ran it

User found `Integrate[..., Method -> "DerivativeDivides"]` closing a benchmark integral
(261's cM-113-232) that the report counted as hard. easy.tsv had been made at v0.6732;
at v0.6750 DerivativeDivides closes it in 0.3 s. 9 of 261's 56 "hard" cases flipped.
- Re-run easy_classify.py on every corpus before a run or a report whose numbers depend
  on it, with the same binary as the run; check the version on easy.tsv's header line.
- A filter that times out must not quietly pass the case: ddTimeout was 30 s with 6-8
  Mathilda processes in parallel; now 120 s.
- Before reporting a corpus as "outside the easy classes", spot-check a few cases by
  hand with the filter's own method.

## 2026-11-26: a corpus rewrite must change only what it claims to

normalize_constants.py first took a sum's content with FactorTermsList, which also put a
non-polynomial sum over a common denominator: 260's one-elem-11 went from
2 E^x x/(1+x) + 2 E^x Log[1+x] + ... to a sum of quotients by (1+x), which
DerivativeDivides no longer closes. Checking f == k g by PossibleZeroQ proved the rewrite
equal, not harmless: it made easy integrals look hard. Found because the reclassification
moved 17 cases from dd to none.
- A normalising rewrite of benchmark inputs must be structure-preserving (divide each
  term by the content; never Together/Expand/Factor the expression).
- Test a rewrite on the classifier as well as on equality: the class of every rewritten
  case must not change (dd -> none is a red flag).

## 2026-11-26: a correct, value-preserving rewrite can still expose an engine bug
- Removing constant factors from the corpora moved cases from `dd` to hard. The rewrite
  was correct (f = k g, all checked). The cause was DerivativeDivides: it found a kernel
  only while a constant kept the kernel visible as a product (g/3 closed, g did not;
  3 E^x closed, E^x did not), and Cancel lost a factor once a radicand sum was flattened.
- Rule: when a neutral transformation changes a decision procedure's verdict, the procedure
  is not invariant where it must be. Test `c f` for several c, fix the procedure, and
  pin the invariance (`test_constant_multiple_invariance`).
- A time-budget change in one file (ddTimeout 30 -> 120 in easy.m) needs every derived
  budget re-checked: easy_classify.py's per-case wall budget stayed 90 s, so slow cases
  were killed and labelled "abort". The driver now reads ddTimeout from easy.m.

## 2026-12-16 — #179: an issue framed as "differs from the reference" is not automatically a bug
- I started fixing Solve to return the reference system's principal value for inexact input. The user pointed out that Mathilda's complete C[k] family is the better answer.
- Rule: before matching a reported reference difference, check whether Mathilda's answer is mathematically correct and more complete. If it is, reply and close as by design. Look instead for the real defect nearby; here it was a false `Solve::ifun` on complete families.

## 2026-12-17 — SI II: section titles name their subject
- §2.1 was titled "SI I, Chapter 2, in Summary"; the user renamed it "A Review of Rational
  Function Integration". A title says what the section is; the debt to SI I goes in the prose.
- Chapter edits are mirrored to the chapter's Claude Doc: pull first, edit the .tex, make the
  same change in the doc with a targeted find/replace (a full re-upload detaches comments),
  then `docsync.py push` and `record` the new export.

## 2026-12-23: release integration (FindFit adversarial campaign)
- Amending a commit to add the version bump leaves it UNTAGGED: the tag step is easy to drop when the
  bump is an amend, not a fresh commit. Tag immediately after the final amend, and before pushing check
  `git ls-remote --tags origin 'v0.73*'` against every `; vX` subject since the last pushed tag.
- `git push origin vA vB vC` with one nonexistent tag pushes NONE of them (the whole push fails), and
  `| grep -c 'new tag'` hides the error. Push tags without filtering the output.
- Two `make` runs in one tree (the Xeus kernel's CMake runs `make libmathilda.a` on every build) could
  archive a 0-byte object mid-assembly: gcc's assembler truncates its output first. Fixed by atomic
  object/archive writes (02ef64483) and `make check-lib-archive`; a stale archive heals by
  `rm -f libmathilda.a && make libmathilda.a`.

## 2026-12-25 — Signal processing: a registration wrapper made every audit pass vacuously
- The signal heads were registered through `sig_register(name, fn, ...)`, which called
  `symtab_add_builtin(name, fn)` inside. Every audit tool discovers heads by scanning the source for a
  LITERAL `symtab_add_builtin("Name", ...)`, so `check-compile-coverage` and `check-packed-aware`
  reported OK without ever looking at the 18 new heads. The tell was that the coverage head count did
  not move. Once the calls were literal, the audit immediately found a real gap.
- Rule: register heads literally and keep any helper for docs/attributes/options only. After adding
  heads, confirm the audit's head count changed, not only that it says OK.
- Also: a CMake suite run right after adding a .c file under a GLOB links against stale objects until
  `cmake ..` reruns. Look for `ld returned` in the build output before trusting a pass.

## 2026-12-25 — a backgrounded `cd`, and a tag on the wrong commit
`cd /repo && (long audit) > log &` puts the `cd` inside the backgrounded job, so
the commands after it ran in the old directory: `git add` with repo-relative
paths failed, `git commit` had nothing staged, and the unconditional
`git tag v0.7411 && git push origin v0.7411` that followed tagged and pushed
the PREVIOUS release's commit. Rules: start a background job with its own
`cd` in a separate tool call; join release steps with `&&` from `git add`
through `git tag` (a failed commit must stop the tag); afterwards check
`git rev-parse vX` == `git rev-parse HEAD`.

## 2026-12-25 — `make check-compile-coverage` has two passes
I ran `python3 tools/compile_coverage.py` by hand from Phase 2 (v0.7408) to
Phase 9 and never its `--precision` pass, which the make target also runs:
every head with a machine kernel or NumericFunction must lower at
WorkingPrecision -> 30. The 23 windows, three waves and GaussianSpline failed
it for six releases. Rule: run the make target (or both passes), not the
script, before a release; a NumericFunction head needs a row in
src/compile/compile_mgd_special.c or a PREC_EXEMPT / PREC_REAL_ONLY reason.

## 2026-12-25 — a gate that evaluates must respect Hold positions
Lifting D3, the new nested gate materialised a packed buffer found below an
argument and then EVALUATED the argument (a materialised complex element is
Complex[x, 0.] until evaluated). For a HoldAll/HoldFirst/HoldRest head that
argument is held code -- a packed value gets into held code by With
substitution -- and evaluating it changed Trager's decision path
(GroebnerLogPart's certificate NonzeroRemainder -> NotPrincipal) with no
error anywhere. A bisect switch that disabled every new nested-aware head
still differed, which is what pointed away from the heads and at the gate
itself. Rule: any evaluator step that rewrites arguments skips held
positions (attrs & ATTR_HOLD*), exactly as argument evaluation does.

## 2026-12-25 — the naming rule covers the aliases, in every file
Over two sessions the signal-processing work wrote the banned two-letter
abbreviation about 300 times (docstrings, spec, design doc, changelog, test and
benchmark comments, commit messages), while checking only for the full product
name. The rule bans the aliases and euphemisms too, and the docs site would
have published the spec text. Rule: before every commit run the full staged-diff
scan given in the memory note feedback_no_mathematica_in_source_or_commits, and
write behaviour on its own terms from the start rather than scrubbing later.

## 2026-12-28 — FindRoot #294: test scope
- Correction: ran the full `ctest -LE nightly` tier (and then reran unrelated Trager/ParallelMixed timeouts) for a FindRoot-only fix. The user: only test suites that use FindRoot.
- Rule: a fix confined to one builtin is verified by that builtin's own suite (`findroot_tests`) plus the gates the change touches (`check-messages`, `check-c99`). Do not run the full tier or debug suites that never call the changed code.

## 2026-12-28: verify an agent's side-bug list before dispatching fixes
The Solve canonical-form agent reported four "bugs in other parts of the system"; I relayed them and launched four fix agents without checking. Three were not bugs: `NumberQ[Overflow[]]` is True in the reference (deliberate since v0.6618), `Cases` with shared-name Alternatives was correct (a misread probe), and `Solve[x^(1/3) == -1, x, Reals]` is `{}` in the reference too (principal power; the real gap was Surd).
Rule: an agent's incidental finding is a hypothesis. Before relaying it as a bug or dispatching a fix, reproduce it on the current binary AND check the reference's answer once (wolframscript, one-off). Say "unverified" when relaying it otherwise.

## 2027-01-02 — Never rewrite test expectations mechanically (campaign II, Phase 1)

- **What happened.** A new suite's expectations were written in InputForm and compared in
  the printer's form. A loop rewrote each failing `Expected` to the `Actual` it printed.
  That was right for the formatting mismatches, but the loop then reached three
  True/False verdicts and flipped them too, matching the first occurrence of the string,
  which was a different assertion. Caught by reading the diff. One expectation was in
  fact wrong (`Int Log[x] Log[1 + x]` needs Li2, so False is right), and the others
  were corrupted by the loop.
- **Rule.** Automate only formatting fixes (the same value, a different printed form). A
  change of value (True/False, a number, "NoSolution") is decided by hand, from the
  mathematics, assertion by assertion. Print all actual values first, then edit.
- **Second lesson, the same step.** A certificate path that runs an expensive decision
  FIRST can cost 10x where a cheap route already decides (the parametric Risch DE over
  Q(a, b): 19-30 s per case against under 1 s). Time the affected suites before and after
  (the 46 s -> 558 s suite was green only because `TimeConstrained[..] =!= False` passes
  on a time-out). Put the new decision where the old route ends undecided.

## 2027-01-02 -- Widening a route past its lemma's hypotheses (Bronstein campaign II, v0.7761 -> v0.7764)

- **What happened.** v0.7761 sent `D H = c` after SPDE to the new linear cancellation pass for
  every top. Its lemma (T21.1) is proved only for primitive and hyperexponential tops. A
  hypertangent top took the same branch (the b = 0 test came before the tangent dispatch),
  and there the pass misses the theta^(j+1) term of D(s theta^j). Result: false "NoSolution"
  certificates (`RischDECertified[0, D[x Tan[x]^2], x, {Tan[x]}]`). The old route behind that
  branch, an integral in K, had been correct for every top. The adversarial review's families
  never put a Tan top under b = 0.
- **Rule.** When a new decision replaces a general route, list the lemma's hypotheses and check
  them at every call site it now reaches, including branches that dispatch BEFORE the
  kind test (`if (b == 0) ... else if (tan) ...`). Put a defensive stop in the new routine for
  the excluded kinds, and brief reviewers to build one family per monomial kind for every
  branch the change touches.

## 2027-01-02: A borrowing constructor outlives its source (v0.7765 use-after-free)

- `risch_deriv_from_rules(rules, &d)` BORROWS `rules`' parts. I freed `rules` right after building `d`, and the Hermite reduction then read freed nodes. The result was flaky recursion, ignored TimeConstrained and a 5 GB blow-up, all of which looked like "a hard integrand".
- **Rule:** for any `*_from_*` view type, free the source only after the view's `*_free`. Copy the pattern of the nearest existing call site rather than tidying the order.
- **Diagnosis pattern:** a hang that varies from run to run, with a stack that will not unwind, is memory corruption until proved otherwise. Measure the depth of the expression being evaluated (a cyclic `Times` chain is freed-node reuse) before chasing algorithms.
- The adversarial review of a NEW path also finds OLD false certificates on nearby shapes (RootSum, ArcTanh): always compare against the previous binary, and fix both classes before release.
