# Struve / Anger-Weber / Kelvin / MeijerG fix campaign (user 2027-01-01; review scratchpad/struve_meijer_review/REPORT.md; brief scratchpad/sfcamp/BRIEF.md)
- [x] D array map: per-element decline fallback (v0.7716-17)
- [x] E Bessel J/Y real kernel, complex K recurrence, Hankel (v0.7718-20)
- [x] A Struve: middle regime, nu~z, complex machine path, large |z| arb, z=0, TC leak (v0.7721-22)
- [x] B Anger/Weber/Kelvin: rays, z=0, TC leak, WeberE band, complex, AngerJ/WeberE[nu,mu,z] (v0.7723-26; ndkernels conflict resolved, nb_eval2_series removed)
- [x] F Airy + bridge zero-ball rule + AiryAiZero fast path (v0.7727-31)
- [x] C MeijerG: r<1 sheet, poles, accuracy, log case, neg axis, TC leak, speed follow-up (v0.7732-36; MG_NO_LD suites pass)
- [x] G Mathieu: TC leaks, char A/B, accuracy, growth region, exponent, band connection (v0.7737-42)
- [x] D[AngerJ/WeberE[n,m,z], z], MeijerG docstring, Kelvin comment (v0.7743)
- [x] Side issues landed: #357 Plot tail (v0.7714), ComplexPlot3D range/box/legend (v0.7715); release 202653 (v0.7715) published, v0.7402 deleted
- [x] ComplexPlot estimator, retuned for the Mathieu kernel (v0.7744)
- [x] H LerchPhi large-a / series / complex power, HermiteH large orders (v0.7749-52)
- [x] I TimeConstrained leaks: Table/Array/Map/Sum/Product/NIntegrate, compile VM, Bessel MPFR + arb ladders (v0.7745-47)
- [x] Log[b, z] kernel at base 0. (v0.7748); UBSan null memcpy in compile.c (no bump)
- [x] J machine Zeta Riemann-Siegel (0.92 s -> 21 us), PolyLog complex order, ND map deadline, remaining arb ladders, tc_on_main_thread; LinkedList stop path (v0.7753-57)
- [ ] Follow-up (minor): cheb_make_result leaves a below-range machine result subnormal (HermiteH handles it locally)
- [ ] WATCH: minimize_tests crashed once at exit on CI v0.7747 ("free(): invalid size" after "All Minimize tests passed."); not reproduced in 9 local ASan runs (incl. 8 under load), a Linux ASan/UBSan dispatch (53154328568), or CI v0.7748. If it recurs, compare logs.
- [ ] Open (not fixed, decided): MathieuCharacteristicA/B complex q (WL labelling unknown); AngerJ/WeberE > 16384 bits timeout leak (uninterruptible arb call); Integrate[AiryAi[x], x]; complex J/Y near zeros ~71 ulp; kernel residuals 0F1/U/2F1 4-8 ulp
- [x] CI green on integrated main (v0.7748: Tests + Build)

# Compile / auto-compilation adversarial round 3 (user 2026-12-31; plan ~/.claude/plans/let-s-run-another-adversarial-purring-token-of-56edc570-7821-4923-a91c-334c00744e46.md)
- [x] Step 0: build v0.7672, agent copy at scratchpad/adv3/Mathilda; baseline bench.m in plan
- [x] Step 1: agents adv-new (9), adv-semantics (6), cov-sweep (coverage map + 2 wrong answers), eff-vm (ranked list)
- [x] Step 2: every claim reproduced (S6 not a bug); triage done
- [x] Step 3 correctness: v0.7674 (13 fixes + With in loops), v0.7676 (Product interpreter path, worktree agent)
- [x] Coverage: Break/Continue v0.7677, int Table bodies + complex loop state v0.7678, multi-iterator Table v0.7679
- [x] Phase 3 cursor v0.7675 (-13..-20%); zero Table v0.7680
- [x] Linear compile time v0.7688; whole-array rebinding v0.7690 (worktree agents); While rotation v0.7689
- [ ] Backlog: built-array fusion, index LICM, superinstructions, integer strip-mining, reduction fusion, call path
- [x] Verification: full unit tier (exactness bugs -> v0.7692; rest load/external/pre-existing), gates, review doc + bench

# Compile[] / auto-compilation review (user 2026-12-30; plan ~/.claude/plans/let-s-do-a-thorough-foamy-brook-of-94b91699-1d42-49ce-ab73-0b91640c79e9.md; review docs/design/compile_review_2026-12.md)
- [x] Review (4 read-only reviews + measured baseline, docs/design/compile_review/bench.m + bench_ref.c)
- [x] P1.1 numloop: +=, -=, *=, ++, -- in Do/For/While bodies (1250 -> ~21 ns/iter)
- [x] P1.2 array-return tax at the CompiledFunction boundary + 10^6 Table cap
- [x] P1.3 uninitialised Module locals (inferred type in user Compile, compound assigns scanned)
- [x] (found) numloop array writeback turned a packed List into a visible NDArray (v0.7624)
- [x] P1.4 integer-iterator Table with an inexact body (v0.7626)
- [x] P1.5 CompiledFunction held in a global, called inside Compile (inlined + per-call identity guard, v0.7627)
- [x] P1.6 top-level read-only Part loop (v0.7628)
- [x] P1.7 fused Total: pairwise via V_TOTAL, threaded map (was sequential: not bit-exact; v0.7629)
- [x] P1.8 correctness leads: JIT initialisers once (v0.7630), CSE fallible hoisting (v0.7631), Ctrl-C back-edge poll (v0.7633), kill switch covers direct callers (v0.7634)
- Review: bench before/after in docs/design/compile_review_2026-12.md (Status). Every P1 item reproduced first; 2 agent claims did not reproduce.
- [x] Open item "interpreter drops packing in a Do Part loop": was the v0.7624 numloop bug (1a48ff082)
- [x] Adversarial pass 1 (Compile/autocompile): non-finite intermediates, 0.^0, Product order, NDArray^0 (v0.7635)
- [x] Phase 2 B1/B3/B4: renaming + compaction, VN CSE fixed (never fired), retarget, sign fold, LICM fallible ops (v0.7636)
- [x] Adversarial pass 2 (JIT/numerics/messages): assigned globals, frozen globals, VM-entry FP flags, Int/Bool results, NDSolve per-point fallback, tile pad (v0.7637)
- [x] Exactness under STRICT_JOIN (Table real iterator, Outer, JIT); real ranges near ulp (v0.7638)
- [x] Phase 2 B2a: OP_LOOP for Sum/Product and LT_I counted loops (v0.7639)
- [ ] Phase 2 B2b While rotation (needs instruction duplication in pass_rebuild); B5 infer_type memo
- [ ] JIT ignores user rules on built-ins (Unprotect[Plus]; Plus[5,1] = ...) -- exotic, recorded
- [x] Efficiency findings 1-7 (v0.7640-v0.7643): global/literal arrays, inlining, exact quotients, loop write-back, entry points, Block, real/list Do
- [ ] Pre-existing failures seen in the full tier (not from this work, all fail at v0.7634): adversarial_regressions (Integrate Gaussian ==), integrate_dispatch (ArcCsch form), deriv (Sum closed form), options (Options[Integrate]), lean_golden, trager_presentation/high_index; check-packed-aware flags NIntegrate (issue #316 commit)
- [ ] Phase 3 VM dispatch

# Plot range: asymptotic behaviour + four curve-plot issues (2026-12-31, agent in a worktree)
- [x] A: Plot`EstimatePlotRange`AsymptoticBehavior; HorizontalAsymptotes shares it; oblique asymptotes in Plot windows; ContourPlot explicit-graph asymptotes; ParametricPlot t -> +-Infinity (v0.7663; Gruntz dummy-symbol leak fixed on the way)
- [x] B1 ParametricPlot pole clipping (v0.7664); B2 PolarPlot several asymptotic directions (v0.7665); B3 region covered once (v0.7666); B4 ContourPlot pole crossings (v0.7667)
- Open: a short stub near a pole in ContourPlot of a function where several levels meet in one cell; PolarPlot's finite-angle directions do not use AsymptoticBehavior

# Plot`EstimatePlotRange (user 2026-12-31; background agent in a worktree) then Plot3D`EstimatePlotRange
- [x] Plot`EstimatePlotRange + Plot3D`EstimatePlotRange (agent, design docs/design/plot_range_estimation.md; merged v0.7632, M_PI fallback fixed at merge)
- Open: Log[x] -> {0, 1.5} and x^x -> {0, 0.56} (332 ms) are narrow; single-feature functions get c +/- 10; candidate public helpers (FunctionPeriod, FunctionSingularities) await the user

# InverseGammaRegularized: complex arguments, accuracy, tests (user 2026-12-30; plan ~/.claude/plans/let-s-implement-inversegammare-parsed-frog-of-943b3cb1-07d3-4891-a97d-3b3818b69793.md)
- [x] Complex machine solver: continuation of the real inverse in ln x (sf_igamma_inv_path), smaller-side Newton step, Legendre fraction for a small Q, decline when only the larger side is accurate
- [x] acb route: complex Newton with precision doubling, seeded by the machine path or the path walked with Q in acb
- [x] Kernels / scalar builtin / Compile (RC_) take complex; grain 1024 (threads); compile_coverage EXEMPT removed
- [x] Found + fixed: arb inverse wrong at >= 30 digits for large a (loose arb lower ball); F-accuracy guard, complement, series to z <= 2a, exact a at 2x precision
- [x] Tried + reverted: double-double targets (no measurable gain; broke the exact-cancellation -> Infinity case)
- [x] Tests: test_invgammareg.c 6 -> 14 groups (accuracy, 3-arg, complex machine/arb, surfaces bit-equal, leaks); leaks --atExit 0
- Review: real machine 34 ms/1e6 (SciPy 499, reference 1186); median 0.36 ulp vs SciPy 0.52; complex 1e5 59 ms; 1000-digit complex 5.4 ms. Remaining limit: the forward GammaRegularized machine accuracy (2 ulp at [2., 0, 2.]) bounds the inverse.

# NSolve with no domain on transcendental systems (issue #318; worker 2026-12-30, scope widened by the user to "full generality, new algorithms if needed"; design docs/design/nsolve_transcendental_systems.md)
- [x] Stage 1: dispatch -- no domain / Complexes + transcendental -> certified real search first, Solve as a probe (ifun counted via solve_ifun_note_incomplete), complete Solve answers unchanged, else every real root + certified complex sample (nsolve_trans.c: Newton seeds, Krawczyk on the realified system on a small box via BnpOpts.box, residual fallback for Arg, conjugate pairs); infinite real set -> NSolve::infsol
- [x] bnp fixes found by the corpus: roundoff_zero counts the rounding of x (tangential root on y == x - 2 Pi), Newton line search on the 2-norm, curved-blob attraction by short LM steps (order-4 contact), "near" by the widest side and Newton converged at a roundoff zero (root on the plane x == 0)
- [x] Corpus tests/nsolve_trans_systems.m (136 systems, independent ground truth) + tests/test_nsolve_trans.c
- [ ] Stage 2: completeness in a region of C^n -- realified Krawczyk search on |Re|, |Im| <= R; needs Taylor-model / centred-form inclusion functions on the tape (E^(x^2) realified: 37 s on R = 2 with the natural extension)
- [ ] Stage 3: polynomialisation (u = E^y, s/c = Sin/Cos with s^2 + c^2 == 1) through the polyhedral homotopy -> complete complex solution sets as C[k] lattices
- [ ] Stage 4: constrained no-domain systems through the same dispatch; singular complex roots by deflation; high-order real contact (Cos[x] == y on the unit circle: order 4) certified quickly instead of NSolve::nsing after ~10 s

# SumConvergence stress corpus (user 2026-12-29: "a stress test corpus for SumConvergence that tests every Method with ~50 challenging examples; use the results to guide further improvements")
- [x] S1 grader + record format (tests/sum_convergence_stress/prelude.m): verdicts PASS / WRONG / GAP / OVERREACH / NOCHECK, parametric answers checked at points
- [x] S2 corpus (805 records), ~50 per method, truths derived by hand (4 parallel agents: Automatic | Ratio/Root/Raabe/Integral/Gauss | Bertrand/Kummer/Condensation/Ermakoff | Dirichlet/Abel/EulerMaclaurin/VanDerCorput)
- [x] S3 C driver (fork per record, timeout, baseline ratchet) as a nightly ctest (name contains "stress")
- [x] S4 run, triage (8 WRONG + 1 crash + 1 unsound region fixed): every WRONG first (soundness), then OVERREACH, then GAP clusters by root cause
- [x] S5 first fix round v0.7549: 724/805 PASS, 0 WRONG; 81 baselined (GAP clusters: parametric Kummer with general b, condensation with symbolic p, Ermakoff/Bertrand records with exp levels, Exp[-a n^2 + b n] timeout, Prime Leibniz, parity Max)
- [x] S6 second round v0.7550: 772/805 PASS, 0 WRONG, 33 baselined (exp(c Log^2) levels, vdC/Diophantine theorem gaps, evaluator-rewritten Abel terms, parity Max, Exp[-a n^2 + b n] Simplify timeout)
- [ ] S7 (optional) remaining 33, each with its records moving to PASS; baseline for the rest; docs + changelog + version per substantive commit

# SumConvergence Assumptions (user 2026-12-29; plan ~/.claude/plans/let-s-thoroughly-research-the-glittery-tiger-of-e0422185-9a90-4ff9-b006-dc1b20b88959.md)
- [x] A corpus_assumptions.m (110-130 records, 10 categories), first-run tally on the pre-change binary, baseline
- [x] B literal-level refinement in the canonicaliser (atomic Refine, Reduce entailment, Element facts, parity rewrites)
- [x] C assumptions inside the generator / sinusoid / definedness / regions_decide
- [x] D readers that need an assumption (base sign, integer exponents)
- [x] E iterate on the corpus; docs (Assumptions subsection), changelog, version per step -- v0.7552: corpus 130/130 (first run 119), 0 WRONG; stress corpus unchanged
# (was) QUEUED after S6 (user 2026-12-29): Assumptions in SumConvergence -- assumptions must shape the decision (signs of exponents, reality of bases, integer/parity of parameters, ranges that cross boundaries), not only refine the final condition; build 100+ difficult examples where convergence depends on the assumptions non-trivially (corpus_assumptions.m in the stress format), then implement.
- Open: Integrate Residue for Sin[a x] Sinh[b x]/Cosh[c x]^2 with complex b (c > Abs[b]) -- the closed form is analytic there; the method needs b real.
# Adversarial review fixes (reports in tasks/review_2026-12-29/{limit,sum,product}.md; started 2026-12-30)
Limit (lead, on main):
- [x] L-W1 complex Direction computed as conjugated real limit (v0.7553)
- [x] L-W2 Direction -> Complexes: values with I -> Indeterminate, essential singularities missed (v0.7553)
- [x] L-W3 series layer: prefactor depending on x (Re/Im/Conjugate/Abs) multiplied into 0/ComplexInfinity (v0.7554)
- [x] L-W4 Abs[x^n/n]^(1/n) -> 1 (oo^0 trap at Infinity), numeric bases too (v0.7554)
- [x] L-W5 (x^n)^(1/n) -> x (true Abs[x]) (v0.7554: now held; Abs[x] not derived for a complex parameter)
- [x] L-W6 multivariate: fixed-angle polar limit taken as proof (v0.7554: rational certified/refuted; non-rational only refuted by axis curves -- open: Limit[x y Sin[1/x], {x,y}->{0,0}] is Indeterminate, truth 0, pre-existing)
- [x] L-W7 L'Hospital returns an Interval (v0.7554 held; v0.7555 value 1 by the dominant-term quotient rule)
- [x] L-W8 squeeze bound for negative powers is a lower bound (v0.7554; v0.7570 restores 1/(x (2 + Sin[x])) -> 0 via a constant lower bound)
- [x] L-W9 Gruntz SAFE list accepts Tan/Sec/Csc/Cot of divergent argument (v0.7554)
- [x] L-W10 Exp[x](Sin[x]+1)/x: Bounded gives 0, Automatic Infinity (v0.7554)
- [x] L-W11 rational functions at ComplexInfinity -> Indeterminate (v0.7553)
- [x] L-W12 one-sided ArcTan branch-cut crossing off the real axis (v0.7554; open: ArcCosh on its cut, the nested-Sqrt Log form defeats the cut reader)
- [x] L-W13 Limit[ArcTan[x], x->I] malformed + Less::nord leaks (v0.7554)
- [x] L-W14 DiracDelta one-sided (v0.7554)
- [x] L-H1/H2 (1+x)^(10^6) hangs (v0.7554)
Sum (worker branch, integrated by lead):
- [x] S-W1 bilateral Indeterminate (v0.7556: held; theta/Csch closed forms are a gap)
- [x] S-W2/W3 machine precision, geometric and Coth (v0.7557)
- [x] S-W4 GenerateConditions False returned unconditioned (already fixed at v0.7552, verified)
- [x] S-W5 Assumptions ignored (v0.7556; open: under Assuming[...] the held Sum is re-evaluated after the assumptions are gone and closes)
- [x] S-W6 multiple-sum conditions (already fixed at v0.7552, verified)
- [x] S-W7 Binomial[0,j] first term (v0.7558: held; natural-start closed form is a gap)
- [x] S-W8 hockey-stick 0^(-1-m) (v0.7558: held; Binomial[n+1,m+1] not produced)
- [x] S-W9 0^(n-2) Kronecker (v0.7558: KroneckerDelta)
- [x] S-W10 Hurwitz pole condition (v0.7556, under GenerateConditions; plain Zeta[2,a] stays generic)
- [x] S-W11 -Infinity lower bound conditions (v0.7556)
- [x] S-W12 n=0 edge values (v0.7558: KroneckerDelta patches)
- [x] S-H1 degree>=5 rational hang (v0.7559: RootSum of digammas)
- [ ] S-H2 N[Sum] of a held slowly convergent series (not touched)
- [x] S-L1 flint_mpoly_mat_rref leak (v0.7560; ~3 KB remains in builtin_linearsolve / flint_mpoly_is_zero after a timeout)
- [ ] S-robustness: $RecursionLimit::reclim on (-1)^k k! E^k/k^k; Method -> "Bogus" silent (open)
Product (worker branch, integrated by lead):
- [x] P-W1 complex-s Euler (v0.7561, v0.7568 for Re s = 1)
- [x] P-W2 -Infinity bound / bilateral (v0.7562)
- [x] P-W3 BesselZero nu<=-1 (v0.7562)
- [x] P-W4 |q|>=1 q-products + Assumptions option (v0.7563; |q| = 1 held without Product::div)
- [x] P-W5 Check[] leaks from the gate (v0.7564)
- [x] P-W6 E^(I/k) Indeterminate (v0.7564, v0.7566)
- [x] P-W7 wrong Product::div (v0.7566)
- [x] P-H1 NProduct hang (v0.7565; NProduct doc line in numerical-calculus.md NOT added -- that file has someone else's uncommitted edit)
- [x] P-gaps 1-2 zero-factor scan, numeric-base q-products (v0.7567); gaps 3-12 open
Found on the way:
- [x] sum_product_families_tests killed (pre-existing at v0.7552): Product[k^(1/k^3)] built Q(10^(1/10^9)) (v0.7569)
- [ ] Limit[x y Sin[1/x], {x,y}->{0,0}] is Indeterminate (truth 0), pre-existing
- [ ] Limit[ArcCosh[-2 + I x], x->0, Direction->"FromBelow"] gives the principal value (cut reader cannot take Im of the nested-Sqrt Log form), pre-existing
- [ ] Limit[(x^n)^(1/n), n->Infinity] held: Abs[x] not derived for a complex parameter

# SumConvergence Methods (user 2026-12-29; plan ~/.claude/plans/let-s-thoroughly-research-the-glittery-tiger-of-e0422185-9a90-4ff9-b006-dc1b20b88959.md)
- [x] M1 suboptions + GaussTest, BertrandTest(Depth), KummerTest(Sequence), CondensationTest(Sequence), ErmakoffTest
- [x] M2 DirichletTest/DedekindTest, AbelTest, EulerMaclaurinTest + Euler-Maclaurin tier in Automatic
- [x] M3 van der Corput tier + VanDerCorputTest
- [x] M4 Diophantine (irrationality measure) tier
- Found + fixed alongside: Not[Not[x]] stole the shared inner argument (Refine[!(a > 1 && a > 2), a > 0] segfault)
- Open: E^(I n Log[n]) is rewritten to n^(I n) by the evaluator and not recognised as a phase
- Rejected (documented): Sommerfeld-Watson, Tauberian

# SumConvergence builtin (user 2026-12-29; plan ~/.claude/plans/let-s-thoroughly-research-the-glittery-tiger-of-e0422185-9a90-4ff9-b006-dc1b20b88959.md)
- [x] P1 symbolic scale record + condition generator (sum_conv_scale.c / sum_conv_cond.c); the Sum gate asks the engine after its numeric tests (parameter-free terms only), the numeric reader stays as the fast first pass
- [x] P2 SumConvergence[f, n] single sums: readers (hypergeometric case tree, exp-log + Stirling, Exp[P], special-function table, eventual normaliser, sinusoids, trig powers, periodic totals), Assumptions, Direction, canonicaliser
- [x] P3 Method -> RatioTest/RootTest/RaabeTest/IntegralTest (boundary completed by the engine)
- [x] P4 interval forms {n,a,Infinity}, {n,-Infinity,Infinity} + definedness
- [x] P5 multiple sums (separable, homogeneous, pure powers incl. symbolic exponents under assumptions)
- [x] P6 Sum[..., GenerateConditions -> True]
- [x] tests/test_sum_convergence.c (148 checks); docs calculus.md + changelog
- [x] (v0.7551, applied 2026-12-30 when SumConvergence assumptions exposed it) Refine/Simplify read assumptions on Re/Im/Abs parts unsoundly -- Refine[Im[x] < 0, Im[x] != 0] and Refine[Im[x] < 0, Im[x] > 0] give True; c > Abs[b] is taken to make b real (the reference does not). Patch: tasks/refine_reim_parts_soundness.patch (abstract the assumptions with the same part map; algebraic mentions only; Re/Im/Abs relations and nested/compound part normalisation). Blast radius when applied (2026-12-29 tier): integrate_residue Sin[a x] Sinh[b x]/Cosh[c x]^2 under c > Abs[b] declines (the residue method needs b real; extend it to complex b with Re[b] bounded -- the closed form is analytic there); also check reduce/lean_golden/trager suites against baseline. SumConvergence no longer depends on it.
- Fixed v0.7554 (was open, lower layer, routed around): Limit[Abs[x^n/n]^(1/n), n -> Infinity] gave 1 (should be Abs[x]); Limit[Abs[((2n+3)/(5n-4))^n]^(1/n), n -> Infinity] gave 1, now 2/5. SumConvergence takes Abs outside the limit.
- Open (lower layer): Refine[Abs[Im[x]] <= 0, Im[x] != 0] stays undecided (False); Refine[0 < x < 1, x > 0] is order-dependent (sometimes x < 1, sometimes unchanged).
- [ ] NEXT (user 2026-12-29: "evaluate and carefully plan/scope each possible new method when we are done with the current dev campaign"): candidate named Methods from an external list -- Kummer (needs a "Sequence" option), Gauss, Bertrand / De Morgan hierarchy, Cauchy-Schlomilch condensation, Ermakoff, Dirichlet / Abel / Dedekind (BV), Euler-Maclaurin, Sommerfeld-Watson, Tauberian (Tauber/Littlewood), van der Corput / Weyl differencing, Diophantine (irrationality measure). Initial triage, to be re-examined in plan mode: Gauss/Raabe/Bertrand/De Morgan/Ermakoff/condensation are already decided by the Automatic engine's scale reading (as named methods they are interface work: what each test can conclude alone, and the boundary-completion rule); Dirichlet/Dedekind is the unimodular-G rule, Abel needs a factor split; Euler-Maclaurin underlies the log-level phase rule; van der Corput would genuinely extend the engine (non-polynomial phases E^(I c n^e), e not an integer, now undecided); Sommerfeld-Watson and Tauberian are evaluation/summability tools, not convergence decision procedures; Diophantine cases (Flint Hills) are open problems -> must stay unevaluated.
- Open (feature): the general Newton-polytope criterion for coupled multiple sums; x^n y^m/(n+m)!; DiscreteLimit/Asymptotic builtins do not exist.

# NSolve: fix every deficiency of the adversarial review (DONE v0.7495-v0.7509; user 2026-12-28: "Each of these deficiencies in NSolve should be fixed"; report scratchpad nsolve_review/REPORT.md)
- [x] (v0.7502) W1 transcendental/constrained (nsolve_bnp.c, nsolve.c bnp/seed/constrained): degenerate-contact spurious roots, 16-root cap + grid removed, infinite sets -> unevaluated + message, constraints into bnp, domain-edge certificate, compactified line, negative bases, scale-free tolerances, WP on over-determined, double-root accuracy, sorting, ProductLog
- [x] (v0.7498-v0.7500, polyhedral v0.7504) W2 polynomial systems (nsolve_system.c, nsolve_via_solve): NSYS_MAX_DIM removed, scale to 512/924 roots (katsura9, cyclic7, quads8), no silent {}, positive-dim -> NSolve::infsolns + witness points, perf within 2x of the reference
- [x] (v0.7496-v0.7497; sparse v0.7505, complex v0.7506, TC v0.7508, degree cap v0.7509) W3 univariate (nroots*.c): tiny roots (exponent scaling), Aberth perf deg 200-400 and sparse x^1000-1, multiple-root accuracy
- [x] (v0.7495; leak v0.7503) W4 Reduce[Sin[x^2]==0 && 0<=x<=5] False (reduce*.c), whole composite-argument class
- [x] Lead: serial integration (one bump+tag per substantive commit), changelog, docs, union suites, final before/after probe table, worktree cleanup
- Open: Reduce TRIGREGION_MAX_MEMBERS = 100000 (older linear path) and the NSolve radical-LCM cap; positive-dim isolated points; deficient-MV systems fall back to Groebner (needs a certified endgame); complex-domain transcendental seeder samples 16 roots (as the reference)

# FullSimplify: relation tables for the Gamma family (issue #284; DONE v0.7494; user 2026-12-28: "add extensive tables of relations for the gamma and related functions in FullSimplify")
- [x] Conditional table src/simp/simp_sf_gamma_cond.c (Gamma[a,0], GammaRegularized[a,0|0,z], BetaRegularized[0|1,..], Log[Gamma], inverse compositions, Schwarz Conjugate, pre-order Abs^2); hooked into the structural walker, Simplify's final assumption pass (simp_has_rounding_head) and an engine pass; replaces the symbol-only Gamma[x,0] string rule
- [x] Engine (simp_sf_gamma.c): GammaRegularized/BetaRegularized canon + refold, Beta[z0,z1,a,b], BetaRegularized symmetry, incomplete-Beta lattice (2 coordinates), Factorial2 parity canon, Hyperfactorial/Subfactorial lattices, E^(k LogGamma), LogGamma reflection (0<w<1), Pochhammer/Binomial upper negation (integer index), Beta refold across a shifted basis
- [x] Engine core: min-corner candidate basis for nshift >= 2; canon count memos keyed on (root, sf_canon_generation()) -- pointer-only memo gave order-dependent results
- [x] FullSimplify.m Consolidate: ties only when no Times node is added (FullSimplify[Gamma[1+a]] stayed a Gamma[a])
- [x] tests/test_simp_sf_gamma.c: 4 new families (2692 checks); docs (design §3.5-3.10, simplification.md, special-functions.md, changelog)
- Review: every identity checked at 30 digits on real + complex points; counterexamples confirm the conditions (LogGamma vs Log[Gamma] at -5/2: -4 Pi I; reflection at 7/3: -2 Pi I). Not done, by design: Abs[Gamma[I y]]^2 under Simplify (result scores higher; Refine gives Pi Csch[Pi y]/y); E^(x + 2 LogGamma[z]) ties; Hyperfactorial[x/2 + k] meets a Power-normalisation limit ((x/2+1)^(x/2+1) vs 2^(..)(2+x)^(..)). ExpIntegralE <-> Gamma[1-n,z] already existed, gated on z > 0.

# NSolve over Reals for transcendental systems (issue #277; DONE v0.7493; user 2026-12-28: "fully general, algorithmic improvements, not patches; >= 20 similar examples and stress tests")
- [x] src/numerical_roots/nsolve_bnp.{c,h}: native interval tape (outward-rounded interval arithmetic + forward-mode interval AD; + - * / int and real powers, Exp Log Sqrt Sin Cos Tan Cot Sec Csc ArcTan ArcSin ArcCos Sinh Cosh Tanh Abs; domain clipping; overflow-safe bounds), CSE by hash
- [x] Branch-and-prune: exclusion by natural extension; Krawczyk K(X) with Y = mid(J(X))^-1: K in int(X) proves a unique root (Newton-polished), K /\ X = {} discards, else prune + bisect in asinh scale; clusters of unresolved minimal boxes -> Newton + residual check; box/time budget polled (tc_deadline_passed), abort-protected
- [x] Over-determined (m > n): certify on a square subset, other equations must contain 0 on the certified box and vanish at the root; under-determined: decline
- [x] Wire into builtin_nsolve for Reals: after the polynomial engines and Solve, before the grid seeder; WorkingPrecision -> FindRoot polish; MaxRoots
- [x] tests/test_nsolve_bnp.c: >= 20 coupled exp/trig/log/hyperbolic systems with exact reference roots (issue's Sqrt[Log[2]]), 1-4 variables, no-root systems, singular roots, domain edges, many roots, timeouts, leaks; stress driver
- [x] Docs (numerical-calculus.md NSolve section, changelog), version bump, commit, close #277

# PRs #249 and #250 (user, 2026-12-26) -- DONE v0.7469/v0.7471: thorough review, then merge to main after the cap-removal agent finishes
- [x] (merged v0.7471, 1 review fix) Review #249 (graphics: Show curve styles, ParametricPlot3D BoundaryStyle, BlueGreenYellow, pole range) in a worktree; fixes on top, no bump
- [x] (merged v0.7469, review fixes: untagged MakeBoxes rules, esntx, attributes, check-box-operators snapshot) Review #250 (Boxes part 1: MakeBoxes/ToBoxes/MakeExpression; touches parse/print/attr/info/core; check tools/box_operator_checks.py for external-oracle use)
- [x] Merged (full unit tier 1024/1024 at v0.7471, battery identical); open from the reviews, maintainer's call: MakeExpression non-string atoms / "" -> ErrorBox, TraditionalForm (-x) y order, MakeBoxes depth >500 hits $RecursionLimit, RegionFunction cuts not outlined, pole-range PlotRangePadding, TimeConstrained ParametricPlot3D leak (older). Was: merge each after main is pushed: GitHub merge commit, then a release commit with review fixes and one bump/tag each; full unit tier; regenerate docs site

# Series: any user-specified number of terms (2026-12-25, user: "Series expansions should work up to any user specified number of terms")
- [x] Series review campaign pushed (v0.7428-v0.7443); full unit tier on main: 5 integration interactions fixed in v0.7443 (MeijerG/BesselK log collection, Abs at Infinity, BesselJ/Y order-1 Sin part), everything else green incl. integrate-family
- [x] (v0.7450-v0.7452, local) Worker (worktree, from v0.7443): remove every term-count cap in series.c -- SO_DENSE_MAX/Series::ordlim, symbolic so_inv N_cap (stops early, lowers O-term), SERIES_MAX_SUM_TERMS, K > 4096, widening-round/slack limits, SERIES_BLIND_RETRY_WORK (derive the order from the denominator valuation instead; keep limit p7 fast), SeriesCoefficient bounded re-expansion; termination by the valuation argument + zero test; TimeConstrained/MemoryConstrained polls; large-n timing table; tests/test_series_unbounded.c
- [x] (v0.7453, local) SD_MAX_LOG_ATOMS = 4 (fixed log-atom table in SeriesData D) -> growable arrays
- [x] (fixed v0.7468: canonical radical/Root coefficients + Limit leading-term probe first; r6_d04b 3.5 s, r3_d04 ~13 s) REGRESSION from the cap removal (full tier at v0.7452): trager_adversarial_r6_d04b (Limit[ArcTanh[u], x -> -1, FromBelow] > 400 s, and the 400 s run printed nothing) and trager_adversarial_r3_d04 (SIGALRM); sent back to the worker; v0.7450-v0.7453 held unpushed until fixed

# Scientific I/O: HDF5, netCDF-4, GRIB, Parquet, Matrix Market via Import/Export (2026-12-25, user)
User: import/export Lists, packed arrays and NDArray as netcdf4, hdf5, grib and parquet through Import/Export; careful design, documented in docstrings, GitHub pages and a tutorial; at least as efficient as numpy's I/O for the same formats. Then (user) an adversarial agent to stress test the additions.
- [x] (v0.7444-v0.7449) Worker (worktree; Matrix Market .mtx for SparseArray added to its scope, user: "highly efficient, extensively documented", benchmark vs scipy.io.mmread/mmwrite and fast_matrix_market): design doc docs/design/scientific_io.md, optional libs (libhdf5, libnetcdf, ecCodes, native C99 Parquet with snappy/zstd), packed/NDArray bulk I/O, tests/test_sciio.c, tools/sciio/interop.py, benchmarks/281-scientific-io vs h5py/netCDF4/eccodes/pyarrow, docs (docstrings, file-io.md, overlays, tutorial, building.md)
- [x] (user) every new external library listed in README.md (optional deps sentence + brew/port/apt lines), $Version / -v string (src/version.c VER_* under USE_*), SPEC.md §1 External dependencies, docs/building.md, CI install lines, libmathilda .pc (check-install) -- sent to the worker
- [x] Integrated v0.7444-v0.7449 + pushed; ecCodes source install at ~/.local/eccodes (brew tarball 403), build with ECCODES_PREFIX=$HOME/.local/eccodes (env var for the tests CMake)
- [ ] Regenerate the docs site (make docs ECCODES_PREFIX=...) after the adversarial fixes land
- [x] (done; integrated as v0.7454-v0.7467, sciio 510/510, adversarial 83/83, interop 86/86 under python3.9 without pyarrow) Adversarial stress agent on the integrated build: corrupt/truncated/hostile files, size/overflow fields, huge dims, dtype edge cases, NaN/missing, strings/unicode, nested groups, round-trip fuzzing against the Python stacks, TimeConstrained/MemoryConstrained interrupts, leaks/ASan; fix what it finds

# Series review + fix campaign (2026-12-25, user: "thorough review of series expansions via Series")
Plan: ~/.claude/plans/happy-enchanting-flask-of-7f68191e-b662-4962-9071-29b1767172a1.md. Review = 4 code-read agents + 344-case battery (numeric residual oracle |f-Normal[s]|/h^nmax, real + complex direction). 279/344 clean at v0.7427; ~45 confirmed findings in 5 workstreams by series.c line range, fixed by parallel worktree agents, integrated serially with a version bump each.
- [x] (v0.7428-v0.7431) WS-A elementary branches + SeriesObj algebra (ArcSin/ArcCos/ArcCosh/ArcSinh branch factor, inline mode, ArcCot/ArcCoth complex lead, Log/power of negative-real constant + non-real u, composed ArcTanh, Exp[Log[x]+x], so_pow_int overflow)
- [x] (v0.7440-v0.7442) WS-B SeriesData calculus/arith (D/Integrate x-dependent coefs and at Infinity, D wrt x0 symbol, f[SeriesData] precision, ComposeSeries old variable)
- [x] (v0.7435-v0.7436) WS-C dispatch + non-analytic + gaps (Abs/Re/Arg/... opaque, BesselJ/I symbolic order at 0, truncated-sum valuation, Zeta at 0 padding, If/Floor jump, LogGamma at 0, Sin[x]^a, PolyLog[2] at 1, LogIntegral at 1, Exp[-1/x^2], missing derivatives)
- [x] (v0.7437-v0.7439) WS-D asymptotics + infinity remap (BesselK[nu,c x] branch, x-dependent order gating, CosIntegral/CoshIntegral I Pi, BesselJ[1] at oo, E^(2x)/Cos inside coefficients, saturating tails, PolyGamma leading term, ArcSinh at -oo, Stirling)
- [x] (v0.7432-v0.7434) WS-E driver/SeriesCoefficient/printer (SC beyond nmax, symbolic centre widening, leading-term >= 13, multivariate inner specs, complex-centre printing, DirectedInfinity centres, SC abort/nested/overflow/unevaluated specs, pgrid message)
- [ ] Integrate serially (bump +0.0001 each, tag), docs (calculus.md, changelog 2026-12-21), battery rerun on main, ctest -LE nightly vs baseline, check-messages, check-c99, leaks
- [x] Definite-integration review (benchmarks/280-definite-integration, corpus of 1213, run at v0.7427): 1089 CORRECT + 19 CORRECT-COND (91%), 1 WRONG, 10 WRONG-DIVERGENCE, 75 UNEVAL, 11 PARTIAL, 8 TIMEOUT, 0 crash. REPORT.md has the gap groups. All four headline findings reproduce at v0.7442. Follow-ups:
  - [ ] WRONG mul-020: Integrate[Exp[-x^2 - y^2], {x, 0, 1}, {y, 0, Sqrt[1 - x^2]}] returns a value with y in it (correct: Pi (1 - 1/E)/4); the iterated-integral driver in integrate.c treats the inner variable as a constant after the outer step fails
  - [ ] PrincipalValue over (-Infinity, Infinity) with a real pole is rejected with idiv (rat-083/085/087/089/091/093/099/105; 1/((x^2+1)(x-1)) should be -Pi/2)
  - [ ] div-043: x^(s-1) Exp[-x] on [0, Infinity), s < 0, prints idiv and still returns Gamma[s, 0] (GRTable entry used outside its validity)
  - [ ] mul-023: Exp[-x-y]/(x+y) on the quarter plane is reported divergent (value 1)
  - [ ] PossibleZeroQ false negative: -3 (Zeta[4, 1/4] - Zeta[4, 3/4])/128 + 6 DirichletBeta[4] is 0
  - [ ] NIntegrate silent inaccuracy: (x-1)/(x^3-1) on [0, Infinity) (rel 6.6e-6), FractionalPart[1/x] on [0, 1], AiryAi over the real line (3.2e84)
  - [ ] Gap groups (REPORT.md): parametric Abs/Sign/Piecewise answers, conditions narrower than the true region, complete elliptic K/E, x -> 1/x symmetry with symbolic exponent, special-function products, log products, Frullani/gamma combinations, Sinc not recognised
- Not fixed (recorded): Puiseux O-term weaker than necessary (correct); log-type asymptotics (ProductLog/LogIntegral) truncation claims; N[LerchPhi[1/100,3,-1/2]] sign (outside Series)

# Signal processing subsystem (2026-12-24, user: plan "core signal processing routines in both matlab and scipy.signal")
Plan: ~/.claude/plans/let-s-plan-the-implementation-indexed-cascade-of-860707c4-d7bb-457c-a7b9-1c51eab72b54.md. src/signal/, machine precision only, System` names, TF+SS core.
- [x] Phase 0: substrate (src/signal wiring, sig_buf, sig_fft + non-FFTW fallback, sig_poly, A_NDFNV opcode, docs page + design doc)
- [x] Phase 1: filtering/convolution/resampling (v0.7404-v0.7407): RecurrenceFilter, ZeroPhaseFilter, Downsample/Upsample, PolyphaseFilter, RationalResample, FourierResample (replaces ArrayResample "Fourier", which is not a Resampling method), ArrayResample, MedianFilter/MeanFilter data fix, WienerFilter, SavitzkyGolayMatrix/Filter, ChirpZTransform, AnalyticSignal, PhaseUnwrap, Detrend, PolynomialDeconvolve, Covariance/Correlation/AbsoluteCorrelationFunction. Deferred: Decimate -> Phase 5 (needs Chebyshev I design); ListConvolve r2c/overlap-add -> Phase 10 perf; the cross-correlation form of CorrelationFunction dropped (left unevaluated; ListCorrelate covers it)
- [x] Phase 2 (v0.7408): windows + waveforms -- Array fast path deferred to Phase 10 perf (23 window heads, WindowSequence, KaiserWindowParameters, Square/Sawtooth/TriangleWave, ChirpSignal, GaussianPulse, Array fast path)
- [x] Phase 3 (v0.7408 spectra, v0.7409 peaks + STFT): PeriodogramArray, WelchSpectrum, SpectrogramArray, CepstrumArray, ShortTimeFourier/InverseShortTimeFourier, FindPeaks (scale space), PeakDetect, SignalPeaks, PeakProminences, PeakWidths
- [x] Phase 4 (v0.7410): TransferFunctionModel, StateSpaceModel, conversions, poles/zeros, ZeroPoleGain, FrequencyResponse, GroupDelay, OutputResponse (discrete), ToDiscreteTimeModel/ToContinuousTimeModel; SecondOrderSections moved to Phase 5. Not done: StateResponse, continuous-time OutputResponse (symbolic/lsim)
- [x] Phase 5 (v0.7411): Butterworth/Chebyshev1/Chebyshev2/Elliptic/Bessel FilterModel (-3 dB cutoff conventions), Notch/Peak/CombFilterModel, SecondOrderSections/ToSecondOrderSections, Decimate. FilterBandTransform dropped: the design heads take every band type
- [x] Phase 6 (v0.7412): Lowpass/Highpass/Bandpass/BandstopFilter (windowed-sinc construction), LeastSquaresFilterKernel, EquirippleFilterKernel, WindowedFilterKernel, FrequencySamplingFilterKernel, MinimumPhaseKernel
- [x] Phase 7 (v0.7413): LombScarglePeriodogram, CrossSpectralDensity, SpectralCoherence, SlepianSequences + {"DPSS", nw}, MultitaperSpectrum, ComplexCepstrum/InverseComplexCepstrum
- [x] Phase 8 (v0.7414): TransferFunctionResidues (+ the Residues form), LevinsonDurbin, LinearPredictionCoefficients, FrequencyResponseFit, PronyFit
- [x] Phase 9 (v0.7414): SplineFilterCoefficients, SplineFilterEvaluate, SplineSmoothingFilter, SymmetricRecurrenceFilter, GaussianSpline; and the --precision coverage pass fixed for the windows/waves (missed since v0.7408)
- [ ] PRE-EXISTING (found 2026-12-25): bench_pack's "user f[v_] over packed" (usr[v_] := Total[v] + Length[v] on a 10^5 packed vector) runs 3.6x its baseline -- 118 us vs ~34 us for the body itself; the same at v0.7402 (built and timed in a scratch worktree), so it predates the signal work; a DownValue applied to a packed argument costs ~85 us.
- [ ] PRE-EXISTING (found 2026-12-25, outside the plan's scope): GaussianFilter on a data array has the wrong edges (GaussianFilter[{1.,5.,2.,8.,3.,9.,4.},1] should start 1.39752, Mathilda gives 1.42603); MedianFilter/MeanFilter edges are in Phase 1 (the window shrinks).
- [x] Phase 10 (v0.7415): benchmarks/279-signal-processing vs scipy (ListConvolve valid region via the FIR engine, MedianFilter/MeanFilter AWARE, polyphase/Savitzky-Golay/peaks speedups), design doc final, USE_FFTW=OFF/USE_LAPACK=OFF build of the signal suites. Not done: the Array[w, n, {a, b}] fast path -- tried and reverted 2026-12-25: Array forms each sample point with the evaluator's flat Orderless Times (i, b - a and 1/(n - 1) combined in canonical order: 3 0.1 = 0.30000000000000004, not 3/10.), which a C linspace cannot reproduce bit for bit, and an Array that disagrees with the equivalent Table in the last bit is worse than a slow one; SignalPeaks' boxed-pair output (~5x scipy at 2.4e5 peaks)

# Integrate Method -> "LaurentPolynomialReduction" (2026-12-24, v0.7399)
Plan: ~/.claude/plans/we-should-implement-our-shiny-rocket-of-aa6c830c-f937-4d5e-82ab-751b04235bf1.md. Algorithm L of the Laurent paper as a .m package (src/internal/laurent/), Method only, partial answers as F + Inactive[Integrate][g, x].
- [x] Setting / Degrees / Substitution / Descent / Finish / Frames / driver (LaurentReduction.m)
- [x] C wiring in integrate.c (lazy load, budgets, method symbol, docstring, presentation budget variable)
- [x] tests/test_integrate_laurent.c (paper's examples + both suites as a ratchet), tools/laurent/{run_suites.m,compare.py}
- [x] docs (calculus.md), changelog, version, check-c99, check-messages, integrate-family tier

## Review: LaurentPolynomialReduction (2026-12-24)
- Parity with the sympy reference: the same 190/191 and 327/384 integrals. LaurentIntegrate (verified) median 0.012 s / 0.008 s against 0.154 s / 0.082 s; through Integrate, with the presentation, 0.12 s / 0.064 s, max 1.2 s (reference 11.8 s / 1.7 s).
- The presentation (Trager's pipeline) dominates the Integrate time: removableForm alone spent 5 s, for no change, on answers with nested constants. Its budget is Integrate`$LaurentPolynomialReductionPresentBudget, default 1 s.
- Bug found and fixed while integrating: Integrate passes the integrand with an expanded denominator, and the residue case evaluated (z f) at 0 before cancelling (0/0), so comparison #96 declined through Integrate only.
- integrate-family: 280 suites. Four Trager suites hit SIGALRM / failed at -j8 and pass serially (load).
- [x] PRE-EXISTING leak FIXED in v0.7400 (user: "Let's fix the existing memory leak"): Integrate[1/(1 + t^2), t, Method -> "BronsteinRational"] leaked 2 nodes, Integrate[1/(2 + t^2), t] 14. The cause was intrat.c's `if (simplified != stripped) expr_free(stripped)`: intsimp_log_to_arctanh returns expr_copy(stripped), the same pointer, when no Log pair folds (ArcTan-only answers). The compute_deriv attribution was wrong: the node pool recycles nodes, so leaks' malloc stacks are stale; build expr.c with -DMTH_EXPR_NO_POOL for the true site.
- Not done (paper's open items): invisible poles outside Sigma, conjugate poles over a quadratic extension, non-tight reductions (Prop. 8.1 bound), more than five centres.

# SI II second-pass review: the Mathilda issues (2026-12-24, user: "triage and then fix each"; the named file says "None", the list is second-pass/mathilda-issues.md)
Plan: ~/.claude/plans/cozy-wobbling-thacker-of-1939f74c-73b2-4687-9fec-462738940c30.md. Worktree Mathilda-si2, branch si2-issues.
- [x] #18 D of a RootSum with an x-dependent polynomial (silent wrong answer); Trager verifier differentiates along the curve
- [x] #1 GenericConditions per Definition 14.2.1 (a = 1, a = 4, a^2 + 1 = 0 found)
- [x] #7 even-degree argument beside InfDivisorData; tests that elementary even-degree integrands are never certified
- [x] #3 explicit roots of z^8 + c, z^12 + 1; #2 A.5 353 leaves, continuous, 2.1 s (logand power at the root); #5 4 s (goal 2 s not met)
- [x] #10 per-factor stage on one-point models of positive genus ("Pt" reference place)
- [x] #6 ParallelMixed torsion step in genus >= 2 (HypSum)
- [~] #4 Bertrand A.1: declines in 30 s naming 78 E over a degree-6 field (btOption["GeneratorTime"]); no answer (it needs a generator over Q: not Bertrand's method)
- [x] #8 #9 #11 #12 #13 #14 #15 interface; #17 TraceRadical / Idealizer / ContinuityRepair
- [x] integrate-family after each phase; full unit tier, check-c99, check-messages before release

## Review: SI II second-pass review (2026-12-24)
- Not reached: #5's 2 s goal (4 s); #4 an answer (decline instead); the API gaps of #17 that need a design.
- Book-side notes reported, not made (SI-II is another session's): #7 proposition narrower than the code; #16 GoursatSqrt box (no defect); transcript driver filter; the conservative conditions in ch14; transcripts that change.

# NDSolve polyalgorithm follow-up (2026-12-23, user: "Yes" to fixing the 3 gaps)
Battery: scratchpad/poly/battery{,2}.m. Three worktree agents:
- [ ] discont: switching functions in the RHS as events + Filippov sliding (y' == -Sign[y - 0.5] -> 1e25, reference 0.5); ndsolve_discont.c, ndsolve_events.c
- [ ] hooks: stiff loop honours MOL/FEM hooks (jac_csr_hook sparse LU, mass matrix), watchdog for MOL (KdV >120 s vs reference 0.17 s); remove the newton_hook -> classic routing
- [ ] autoorder: Automatic picks the ExplicitRungeKutta order from the precision goal (DP5 always: 794 vs 139 steps on Arenstorf at 1e-10); un-pin interp_fastpath DOPRI5 values
- [ ] integrate serially, full tier, gates

# NDSolve review campaign (2026-12-23, user: full review vs scipy / reference, all methods, machine + MPFR; "start several agents")
Brief: scratchpad/campaign/ndsolve_brief.md. Five worktree agents, file-owned; docs + changelog to scratchpad/campaign/ndsolve_<x>.{docs,changelog}.md; lead integrates serially (bump each).
- [x] rk: ExplicitRungeKutta orders 2-9, Extrapolation, DoubleStep, Projection, SPRK (ndsolve_rk.c, tableau.h, euler.c)
- [x] stiff: BDF, Adams, LSODA, StiffnessSwitching, ImplicitRungeKutta families, LinearlyImplicit; Jacobian/LU reuse (ndsolve_implicit.c, adams.c)
- [x] mpfr: every method at WorkingPrecision; Taylor, extrapolation; compiled MPFR RHS (ndsolve_mpfr.c, taylor.c)
- [x] core: forms, DAE, delay, BVP, WhenEvent, InterpolatingFunction, options/messages, compile cliffs (ndsolve.c, common, events, compile, funcinterp.c)
- [x] mol: MethodOfLines PDEs, stencils, banded/sparse Jacobians (ndsolve_mol.c, stencil, operator)
- [x] (user, mid-campaign) implement EVERY DE solver in the reference AND scipy (union); per-owner list in the brief ADDENDUM; scipy names as Mathilda Method aliases; FiniteElement scoped honestly (mol)
- [x] integrated: mol v0.7387, core v0.7388, stiff v0.7390 (+ hooked classic steppers for newton_hook problems, Extrapolation registered), mpfr v0.7391
- [x] rk: reconciled (shared nd_limit_step / nd_poll_stop / nd_step_monitor, watchdog, events) and released v0.7394; full unit tier 993/993
- [x] DECISION (user 2026-12-23): NDSolve machine-precision default AccuracyGoal stays MachinePrecision (accuracy on decaying solutions), documented divergence from the reference's WorkingPrecision/2
- [ ] follow-up: stiff loop honouring newton_hook/jac_csr_hook (MOL/FEM on the new BDF/Radau)

# FindFit campaign close-out (2026-12-23, user: "fix 2-4 and re-run 5")
- [x] 2. (v0.7383: LM 0.13 s, Automatic 0.5 s; overflow-guard in Plus) FindMinimum on a 1e5-term sum of squares: LM 12.4 s, QuasiNewton 47.7 s vs FindFit 0.038 s. Fix: anti-unify the residuals (one template, numbers varying) into data columns -> FindFit's vectorised LM; lift the 2000-square Automatic cap
- [x] 3. v0.7385: Newton / CG / PrincipalAxis at WorkingPrecision, full digits vs mpmath
- [x] 4. v0.7386: option tables vs parsers, make check-option-defaults (157 heads, BASELINE empty). Follow-up: options wrapped in a list {opt -> v} fail for 92/157 heads
- [x] 5a. Re-measured (v0.7384): ahead of scipy and the reference on every case; 1e6 142 ms. Open: explicit QuasiNewton on a 1e5-term sum 50 s (reference 16 s)
- [x] 5b. Adversarial round 3: 18/19 round-2 fixed; 13 new -> optimisers v0.7392, Fit #2/#7 v0.7389; evaluator #1 SetOptions isolation (make check-setoptions-isolation) + #4 recursion-limit recovery released v0.7393; open: #12 template fallback on x=0 rows, FindFit tag leftovers

# Adversarial findings campaign: FindFit / Fit / FindMinimum family (2026-12-23)

Plan: ~/.claude/plans/pasted-content-id-8f88-*.md. Reproducers: scratchpad/adv/. Workers (worktrees): setoptions (B6), optimisers (B1-B5).
- [x] A1 LM scale invariance (MINPACK scaled step test; MPFR refine relative)
- [x] A2 E^machine -> Exp (scalar, delist fallback, compile fallback)
- [x] A3 IRLS driver + vertex/equioscillation polish (L1, Huber, Deadzone, Inf, LASSO, TV) for Fit, linear and nonlinear FindFit; scaled CD LASSO; scaled + polished Fit general path
- [x] A4 FindFit box-only constraints stay on LM; exact bounds at MPFR
- [x] A5 forms/messages: Infinity bounds, MaxIterations -> Infinity, Xor/Nand/Nor -> DNF, fitc, fitp for constants, norm parse, smooth Penalty, Newton nonsmooth
- [x] A6 WP Infinity exact properties; Automatic = lowest data precision
- [x] B5 FindFit's part: ff_interp / ff_eval_model park unwinds, ff_msg silent while pending (v0.7376)
- [x] B4 FindMinimum Method -> "LevenbergMarquardt" via find_fit_lm_residuals, GN refine at WP; lmnsq/lmcons (v0.7376)
- [x] B7 autocompile array-result leak (Table real iterator)
- [x] Integrate workers: optimisers v0.7375, setoptions v0.7377 (+ Xeus atomic-build fix 02ef64483, no bump); full unit tier 982/982; check-c99/messages/packed-aware OK; pushed with tags
- [x] Adversarial round 2: ~1700 probes, 19 new findings (report scratchpad/adv2/report.md, repros adv2/repro/f*.m)
  - [x] v0.7378: #1 constraints in every arm (regression), #3 deadzone+reg (exact active-set fc_active_set), #11 + matrix (nsmooth reroute, max-norm epigraph + Remez)
  - [x] v0.7379: #4 projected GN at WP, #5 coefficient snap, #6 numloop E^x, #7 LM scaling, #9 precision Automatic + opaque WP, #13 Throw normf, #14 ivar, #15 linalg stderr, #16 nonfinite fitm, #17 t[1], #18 Fit/FindFit complex + SparseArray
  - [x] v0.7381 (worker): #2 NMinimize |x|<=210, #8 PrincipalAxis two-start, #10 QN scale, #12 spurious cvmit/lstol, #17 FindRoot c[1], #18 FindMinimum/FindRoot forms, #19 optimiser tags; integrated; full unit tier 983/983. Open: FindFit LM ff_prepare_compile ~6 s on 1e5 symbolic residuals (FindMinimum Automatic LM capped at 2000 squares because of it)
  - [ ] leftovers (cosmetic): FindFit Indeterminate data -> FindFit::fitm (reference) not fitd; FindFit::wprec wording; unused parameter 0.0 vs reference 1. + ::fmgz
- [x] Cyclotomic (user 2026-12-23): v0.7380
- [ ] Option tables vs parsers (found by the SetOptions worker; matter now that SetOptions works): Modulus -> 0 in PolynomialGCD/LCM/Quotient/Remainder/QuotientRemainder/Solve; FixedPoint(List) SameTest -> Automatic; MinimalPolynomial Extension -> None; NRoots WorkingPrecision -> MachinePrecision; NLimit/ND Scale -> Automatic, ND Accuracy/PrecisionGoal defaults; LinearSolve ZeroTest -> Automatic; HessenbergDecomposition Pivoting/TargetStructure; NDEigenvalues Method/DependentVariables; parsers ignoring :> options (PolynomialGCD, PrimePowerQ)

# FindFit (issue #237) -- plan (2026-12-23)

Plan file: ~/.claude/plans/pasted-content-id-8f88-*.md. New src/find_fit.c; shared core exported from src/fit.c.
- [x] Export Fit core via fit.h (data reader, design builder, buffer solver, option parser); extend FitRegularization (Variation/TotalVariation/Curvature/rfun/list) and NormFunction (Huber/Deadzone/Penalty); Fit properties
- [x] find_fit.c: parse, linear arm -> fit_coefficients, LM arm (compiled vector residual+Jacobian, hoisted shared subexpressions, box projection, quadratic reg, monitors, goals), FindMinimum/NMinimize arm (opaque objective for smooth, explicit + NelderMead polish for non-smooth), MPFR Gauss-Newton refine, properties
- [x] Register: SYM_FindFit, core_init, docstring, arity, Options[FindFit], pack.c AWARE/INT64_OK, compile_coverage EXEMPT
- [x] tests/test_find_fit.c (unit) + tests/test_find_fit_stress.c (nightly); leaks --atExit 0, valgrind = startup baseline
- [x] Docs (numerical-calculus.md, linear-algebra.md, changelog 2026-12-21), v0.7372 bump + tag, gates, full unit tier (981/981)
- [x] Reply on and close issue #237 (v0.7372, 44ccbc2fd)
- [x] NEXT (user, 2026-12-23): adversarial agent stress-testing FindFit, Fit, FindMinimum (and NMinimize, LeastSquares) once FindFit is pushed and #237 closed; triage + fix its findings
- [x] NEXT (user, 2026-12-23): fix Coefficient for the constant term -- the reference makes Coefficient[expr, 1] Coefficient::ivar (unevaluated; the constant term is Coefficient[expr, x, 0]); Mathilda answered 0 / garbage. Fixed, plus Coefficient[a + 2 Sqrt[2], Sqrt[2]] = 2 (v0.7373)
- [ ] Adversarial findings (18): plan + fix campaign (plan mode)

## Review: FindFit (2026-12-23)
- Faster than scipy curve_fit and wolframscript FindFit at every size measured (9 pts: 97 us vs 285/539; 1e5: 24 ms vs 28.5/114; 1e6: 197 ms vs 484/1890).
- Found on the way and fixed: E^packed ~70x slow (interpreter) and pow-lowered in Compile (2.5x, 1 ulp off Exp); Fit's general objective used Norm[r] where ridge/LASSO minimise ||r||^2.
- Own bugs caught by the tests: fm_parse_var_spec var is borrowed (crash with indexed params); Jacobian stride with regularization rows (wrong Tikhonov fits); MPFR "tiny step" judged in double (WP answers right to ~20 digits only); final GN step rejected below F's rounding (1e-9 off); fresh symbol names per call grew the intern table; cand array leak.
- Non-smooth norms: gradient search stalls on kinks -> explicit objective + NelderMead polish; at a WorkingPrecision they keep the machine answer with FindFit::nsmooth.

# SI II Chapter 5, Integral Bases -- plan and first draft (2026-12-18)

Plan (book-plan doc §5.1-5.6, ~28 pp.): Bronstein's style (style guide from a study of SI I; drift in ch02-ch04 avoided).
- [ ] Research: Trager 1984 ch. 2 + van Hoeij 1994 + Rybowicz (sources.md); implementation map + verified sessions (impl.md); SI I style guide (style.md)
- [ ] Outline: definitions, lemmas, algorithms and examples per section; keep the forward references made by ch02-ch04
- [ ] Draft si2/chapters/ch05.tex: intro, 5.1 integral closure + idealizer, 5.2 simple radicals, 5.3 van Hoeij, 5.4 normal at infinity, 5.5 the curve record, 5.6 round 2 over Q(params); exercises (rated) + bibliographic notes
- [ ] si2/examples/ch05/*.m sessions; bib/ch05.bib; SI2.tex include; people + concept index entries
- [ ] Build (make examples, make pdf): no undefined refs, no new overfull boxes
- [ ] Independent reviews: mathematics (every claim, every number) and style (against style.md); apply fixes
- [ ] Claude Doc mirror (new-doc recipe), record; commit (book: no bump)

# Trager adversarial review, round 6 -- the final pass before SI II (2026-12-17)

Reviewed at v0.7310. Four read-only reviewers; probes in the session scratchpad (r6/A..D); findings -> docs/notes/TRAGER_ADVERSARIAL_R6.md.
- [x] A: BronsteinLazy (v0.7309, LazyHermite.m) -- never adversarially reviewed
- [x] B: the R5 fix routes (v0.7299-v0.7306): reduced residue divisors, logContentFree, rational residues over constants, PolynomialFieldResultant, Root constants, component split, Q(s) budgets
- [x] C: the Integrate surface + regression against v0.7298 (spellings, definite, real form, messages, constraint frames, session order)
- [x] D: every open item of R3-R5 re-measured at v0.7310, plus the Trager claims in SI II ch01-ch03
- [x] Triage (done) and fix the confirmed gaps (lead: D01, D02, Root surface, A01; agents F1 curve-entry internals B01-B03, F2 hangs D04/B04, F3 bloat D03/D05/B05/B06, F4 book examples C01-C05) (wrong answer > false certificate > internal failure/hang > decline > discontinuity > bloat > perf)
- [x] R6 write-up, tests, version bump + tag per fix, changelog (v0.7311 f7fc55997, v0.7312 106ac5807 shift-lemma bound; book aeed53103)
- [ ] Open after R6: B04 in full (Q(2^(1/6), Sqrt[-3]) built at degree 24 instead of 12), C01 (integral basis at degree 42, > 120 s), D04b (definite through a branch point ~100 s, series phase factors), A02 (Q(params) curves not absolutely irreducible), A03 (lazy route at high y-degree), R4-C07 growth rows; minor: A04, C06, C08-C10

## Review: Trager adversarial review, round 6 (2026-12-17)
- 4 reviewers, ~1,300 calls at v0.7310: one wrong answer (R6-D01, RootSum holding D, outside the integrator), no false certificate, no regression from v0.7298.
- Fixed in v0.7311 (lead + 4 parallel fix agents, squash-merged): D01, D02, Root surface (D/Dt of Root, DerivativeDivides kernels, Root/Surd at the Trager gate), A01, B01-B03, D04a, C02-C05 (book E1/E2/E17), D03/D05/B05/B06 bloat; B04/C01/D04b partly. Full unit tier and integrate family (235) green.
- v0.7312: the qafactor shift search ran to a fixed 32 instead of the lemma's bound (found by the ch03 claim audit).
- Book: ch01 completeness sentences restated to the actual state; ch03 shift search; 2.1 retitled; algorithm boxes and smaller transcripts.

# Trager for general algebraic function fields F(x, y) = 0 (2026-12-08)

Plan: ~/.claude/plans/now-that-we-have-steady-teacup-of-bc6a232a-986c-4a5d-995c-9147789b2e96.md; design notes in docs/notes/TRAGER_PLAN.md ("General curves").
Generalise src/internal/trager/ behind a curve record ("Kind" -> "Radical" | "General"); the simple-radical engine (with Kummer/Unnest) stays the fast path, the general engine runs only after a decline.

- [x] P1 docs: TRAGER_PLAN.md "General curves" section, delta_alpha derivation, this checklist
- [x] P2a (v0.7035) c["IntegralBasisData"] (exact {N_d, D_d}) over Q + TimeConstrained polling in the van Hoeij loop
- [x] P2b C: van Hoeij IntegralBasis over Q(theta) (v0.7038: ac_intbasis_nf.c, Extension -> a, IntegralBasisData {t, mu}; etale fibre split + branch cache: deep curve >60 s -> 0.07 s; alg_curves_nf_tests)
- [x] P3 C: IntegralBasis over GF(p), p > deg_y F (nmod / fq_nmod), Modulus -> p; tests (v0.7036, alg_curves_modp_tests)
- [x] P4 C Products kernel reads the sparse general tensor; nativeIdeal + elementInverse native on general records (v0.7039; 4-14x on general torsion)
- [x] P5 (v0.7035) CurveGeneral.m: record (num/den, tensor, E/M, delta, genus, dim L(1)); Arithmetic.m dispatch; test_trager_general_curve
- [x] P6 (v0.7035) shift x = a + 1/z (+ yh = Y/z^k: monic, no monic-model blow-up), coupled Hermite (Ch 4 eq. 11), R(Z) by norm; test_trager_general_hermite
- [x] P7a (v0.7035) idealSum, delta_alpha = <D_a> + <D_a, G - alpha D'>^e over D_a = gcd(D, Norm(alpha D' - G)), principality, genus-0 complete
- [x] P7b goodPrimeGeneral + torsion order mod p (v0.7037: TorsionGeneral.m, PlaceCounts -> class number, reduced classes on an inert-infinity frame, two-prime rule)
- [x] P8a (v0.7035) Surface.m (atoms, primitive element, lex GB shape position), TragerIntegrateCurve[f, {F, y}, x], $GeneralCurves (pinned only), $LastEngine, dispatch after radical/Kummer/Unnest declines
- [x] P8b (v0.7041) number-field constants on general curves (base stages over constNF[], absolute residue fields, relTrace/relToZ orbits, constantSplit, record memo); [T] Ch 3 K0 (generalConstantField, answers over Q via c -> gamma); Kauers on general curves (original coordinates); radical-through-general differential suite (29/30 agree, 1 general timeout); Surface/TragerIntegrateCurve/$GeneralCurves/$LastEngine done in P8a
- [x] P9 FriCAS stress corpus (v0.7040): `--general`, 157 general-curve integrands + 125 DDI nested radicals; 0 WRONG / 0 DISAGREE, BASELINE_GENERAL 2; fixed orbit log part, RootSum curve check, kLCM mod p, polynomial derivation, general trace certificate + third-prime screen, small-multiple fallback, ramified powers mod D_alpha, FriCAS per-session cwd
- [ ] Follow-ups from P9: (d) DONE (unreleased: Trager completeness) -- split frames over any unramified fibre (unit-leading reduction) and residue fields over GF(p^f) (fallback); was: frame over any single place at infinity (or Hess multi-place reduction): Kummer curves at p = 2 mod 3 and biquadratic covers have no inert fibre, genus 3 then costs ~p^3 place counts (curve10/12-rand2 time out); (e) ramified residue divisors over large fields: use the true max ramification index instead of e = m (DDI euler 6-iii-n3, genus 7); (f) RootSum derivative of degree >= 8 does not collapse to a rational function in Mathilda (curve check falls back to points)
- [x] Trager completeness audit (unreleased: Trager completeness): every throwUnimplemented site + the general engine's completeness declines classified user/internal/dead (TRAGER_PLAN.md "Completeness audit (v0.7045)", tests/test_trager_completeness.c); dead: TorsionModP:frame-root (trager; Jacobian.m first bound decline dead from the pipeline but kept as jacOrder contract); new sites TorsionGeneral:no-good-primes / :class-number; fixed: constant-field and Q(i) primes skipped by the general torsion, inexact complex declined
- [ ] Completeness follow-ups from the audit: (q) high genus (>= 13): no good prime with p^genus <= 4*10^7 -- L-polynomial or orders without the place counts; (r) native GF(p^f) (fq_nmod) in the FLINT polymat kernels, so residue extensions can come before large primes (now a fallback: 50-100x slower); (s) K0 route under constants finds no compatible residue prime ({y^6 - 2 (x^3 + 1)^2, y}); (t) Q(i) in the general record (kInvNotUnit; the D02 reproducer y^4 - I (x^3+1)^2 is answered by the Q(s) route since v0.7296, the record itself not yet changed); (u) TragerGeneral:constantField is a control-flow signal, give it its own tag; (v) residue-field-QI/NF -> residueFieldTowerK0; (w) transcendental constants (Pi, E) as parameters
- [ ] Completeness campaign (user, 2026-12-10), in order of tractability:
  - [x] (u) the dim L(0) > 1 signal is the tragerFail class "ConstantField" (the site remains for the genuine gap at :677)
  - [x] (s) K0 route under constants: degree-12 residue field without degree-1 primes; GF(p^f) primes above the constant field's degree-1 prime (NONELEM ~90 s)
  - [x] (t) Q(i) on a general curve over Q: split by conjugation (gaussianParts); a curve with I in it remains
  - [x] (v) residue-field-QI / -NF -> residueFieldTowerK0, and constantLinearSplit for constants that only multiply (sites deleted)
  - [x] (2a) radical constant beside a parameter, not a factor: constantLinearSplit over Q(params)(gamma), denominator by its norm cofactor, 20 s budget (x/((x^2 - Sqrt[3]) Sqrt[x^2 + a]) elementary); left: constants inside the radicand beside parameters; 1/((x - Sqrt[2]) Sqrt[x^3 + a]) past the budget
  - [ ] (2b) Root constants without a primitive element, not a factor: measured -- MinimalPolynomial (deg 175) 0.035 s, but the engine over a degree-175 constant field does not finish in 280 s; site kept (immediate decline); possible route: non-elementary half by reductions at degree-1 primes of Q(c) (design note in TRAGER_PLAN.md)
  - [x] (i) conjugate-component answers by interpolation in gamma (integrateGeneralCurveConjugates, exact curveZeroQ); degree-1 components
  - [x] (w) transcendental constants: x-free factors out (tragerConstantFactor), one Pi or E as a parameter (tragerTranscendentalParameter); left: Pi with E, radical constant beside a parameter (not a factor), Root constants without a primitive element (not a factor)
  - [x] (r) native GF(p^f) (fq_nmod) in flint_polymat (PM_FQ; K0 witness 93 s -> 1.9 s); extension-first measured slower (curve10-rand2 3.4 -> 9.6 s, nested-cube-04 16 -> 180+ s): off; native scalars (FLINT`FiniteFieldReduce, kc/gfModQ 6.6x) done, extension-first re-measured and still off (curve10-rand2 3.0 vs 2.4 s, nested-cube-04 178 vs 18 s)
  - [x] (4) outside the class declines: non-algebraic (nonAlgebraicDecline), zero divisor of a reducible radical (site deleted); open: transcendental functions keep the Incomplete class (user question), log part over parameters with large splitting fields: non-elementary half done (paramTraceCertificate, a trace certificate at a good specialisation; witness 0.15 s), elementary half open (logands over Q(a)(splitting field))
  - [x] (q) high genus: first prime only needs h (second prime by the Weil bound), infinity frame, PlaceCounts r <= 40, radical BSGS hands over to the general engine past a budget (genus 13: >300 s -> 7.5 s, FriCAS 43 s); open: no first prime (3 bad, 5^g out of range) -> p-adic L-polynomial; constants in the equation with a genus-lowering theta (lift fails everywhere) closed v0.7298: Tuitman over K (TuitmanK.m, Theorem T')
- [x] P10 (v0.7041) spec (calculus.md), changelog, docstrings ($GeneralCurves, generalCurvesQ), completeness baseline; cascade gate DECIDED: general engine on at stage 16a inside $TragerCascadeBudget, never resumed (DDI: +4 answers, declines ~10 s instead of <3 s)
- [x] Timeout optimisation (unreleased): closed-point PlaceCounts (Zech, p-power map), modular idealInverse / residue ideals / supports, order mod p per prime, degree-0 lattice for large trace functionals, incremental small multiples (TRAGER_PLAN.md "Where the stress timeouts went")
- [x] Remaining timeouts (unreleased: Trager remaining timeouts): (k) the integrand's own field by resultants (curveFromIntegrandField: chebychev_2-i/ii, inverse_function_2-iii ELEM); (l) class number on demand (small multiples, second prime by generalOrderModPGiven, screen without h: nested-cube-05 NONELEM 30 s, nested-cube-04 51 s); (m) orbits first in positive genus (nested_19-vi 21 s, nested_17-ii 11 s), Q-basis with scaled residue field, Galois images of basis divisors, division-free residual; trace pre-check off (TRAGER_PLAN.md "The remaining stress timeouts")
- [x] (n) nested_17-iv (unreleased: nested_17-iv) -- 900+ s -> 24 s, elementary: the chain was the no-frame small multiples of the Q-basis divisor over Q(t), t^6 = -243 (Hermite forms of 443/885/1328 digits, weak Popov forms 7.3/148/988 s, ideal powers 47/133 s); now principality modulo one prime (a proof of absence), the regular row alone from images (certified generator), the multi-modular weak Popov form (same form, certified), and the small multiples from images of I -> HNF(I^N) -> form -> row (checked by the residual, rerun without shortcuts on failure). Products of a large ideal by a small factor with two checked generators (12 rows instead of 36; 9.0 s -> 2.4 s). Switches ModularWeakPopov / ModularPrincipalTest / ModularSmallMultiples / TwoGeneratorProducts; test_modular_principal. Stress --general: TIMEOUT 1 -> 0, FRICAS-ONLY 1 -> 0 (euler 6-iii-n3 elementary, 29 s), 0 WRONG / 0 DISAGREE; BASELINE_GENERAL 0
- [ ] Still open: (n2) nested_17-iv's remaining 24 s: ~6 s of ideal products (I = Prod delta_i^c_i), trace certificate 4 s, residue ideals 3.5 s, orbit attempt 3 s -- (p) applies: the multi-modular HNF's images and certificate scale with the generator count; (o) residue fields without a degree-1 prime above small p push the first good prime to 41-61 (PlaceCounts 13-40 s at 41^4): reduce divisors over GF(p^f) (#J(GF(p^f)) from the same L-polynomial; needs a GF(p^f) field type); (p) the multi-modular HNF over Q(theta) spends ~90 ms per prime on 42-row images (native nmod images measured no gain): fewer rows (two-generator factor) or a cheaper certificate
- [ ] Follow-ups from P8b: (g) native adjugate over Q(theta) of the record (10 s on a degree-46 6x6 matrix; build Winv from the triangular van Hoeij basis and the normalisation transform instead); (h) trace certificate over Q(constants) (relative trace functionals); (i) K0 answers whose log constants lie beyond K0 (sum over the conjugate components); (j) Kauers when the remainder in x is not squarefree (poles over singular points)

## Review: Trager for general algebraic function fields (P1-P10, v0.7035-v0.7041)

- Shape: the radical engine stays the fast path (154 of 282 stress cases); the general engine runs after the radical, Kummer and Unnest routes decline, on one plane curve by a primitive element, or on an explicit curve.
- Correctness: FriCAS stress 282 cases, 0 WRONG / 0 DISAGREE; differential suite 29/30 agreeing (1 general timeout, no contradiction); every answer verified by differentiation; certificates only from complete constructions (holomorphic residual, torsion orders mod primes, trace functionals).
- What the stress run taught: field size, not curve size, is the cost driver -- splitting fields (orbits instead), Q(constants) as radical expressions (number-field base instead), relative residue fields with literal radicals (absolute fields instead), unneeded constants (linear split).
- Open: the inert-fibre frame mod p (d), ramified divisors over large fields (e), RootSum collapse (f), and (g)-(j) above.
- [ ] Follow-ups found: (a) van Hoeij slow at a high-multiplicity point at infinity (Sqrt[x] Sqrt[1 + Sqrt[1 + x^3]]/x: 284 s, z^48); (b) log arguments over large residue fields (degree-8 Root presentation, 7103 leaves); (c) DONE v0.7040: (1 + x)^(1/3)/(Sqrt[x] + 1) non-elementary in 3 s by the general trace certificate

# Bertrand's hyperelliptic integration, src/internal/bertrand/ (2026-12-03, v0.6983)

Plan: ~/.claude/plans (approved). Paper: "bertrand 1995 - hyperelliptic integrals.pdf".
Method -> "Bertrand"; gated Automatic stage before Trager; even degree via a rational root or a root over Q(theta).

- [x] Mumford.m (Cantor over GF(p); Hensel/CRT/generator over K) + test_bertrand_mumford
- [x] Model.m + Hermite.m + test_bertrand_hermite_torsion
- [x] Residues.m + Torsion.m + Orbit.m (per-orbit, trace certificate) + tests
- [x] LogPart.m + Pipeline.m; paper examples end to end
- [x] C wiring: Method -> "Bertrand", Integrate`Bertrand, Integrate`BertrandCascade, docstrings, messages
- [x] Even-degree transform (rational root, Q(theta) root)
- [x] Cascade gate + stage before Trager, $BertrandCascadeBudget
- [x] Corpus + driver + benchmark 269; differential suite vs Trager / GeneralisedGoursat
- [x] Profile vs Trager
- [x] Docs (calculus.md), changelog, version, commit + tag
- [ ] Speed target (>= 95% of shared cases at least as fast as Trager): 73% overall, 91% on odd-degree models; open: Q(theta) models (median 0.8x), fixed per-call overhead on fast cases
- [ ] 12 Bertrand timeouts on benchmark 269 (mostly Q(theta) models of GeneralisedGoursat's genus-1 corpus)
- [x] v0.6984: nested radicals under Method -> "Bertrand" through Trager's Unnest.m pre-pass (btUnnested); B9 nested family (15 cases); tests
- [x] v0.6985: Bertrand first at the cascade's nested-radical stage "16a" (gate CascadeGateQ["BertrandNested"]). Profiled: the 5-12 s on B9 was NOT Trager -- it is DerivativeDivides / Linearity, the 3 s ParallelMixedTower probe, and ParallelMixedSpecial after a certificate; so the gain is small (DDI: 72 gated, 4 answers, 1 cert, declines 0.15 s total)
- [x] v0.6987: after a Trager/Bronstein budget expiry, ParallelMixedTower gets a 3 s probe, then the resumed method, then ParallelMixedTower in full (DDI: +3 answers, 0 lost, -77 s)
- [ ] Follow-up: multmeth-m2-inst now returns Trager's 5171-leaf answer instead of ParallelMixedTower's 348 leaves (7 s instead of 29 s)
- [ ] The ParallelMixedTower probe at "16a" (3 CPU s) runs past its budget (4.2 s on nested_9-ii outside the cascade; 24-144 s under a bare CPUTimeConstrained) -- the dominant cost of slow nested integrals that reach the stage
- [ ] Pre-existing, not from this work: integrate_symmetry_tests leaks 8 bytes on Integrate[UnitTriangle[x] Cos[x], {x, -2, 2}] (fails identically at HEAD's integrate.c)

## Review
- 732-case benchmark: 0 WRONG / DISAGREE / false certificates across Bertrand, Trager, GeneralisedGoursat, Automatic.
- The benchmark found a false-certificate class (bad prime: images not Mumford pairs) -- fixed by requiring A | B^2 - f mod p.
- Bertrand decides 690/732 (Trager 727); median 0.064 s vs 0.122 s; answers 27% smaller.
- v0.6984 nested radicals: 747-case rerun, 0 flags; B9 Bertrand 11 verified / 3 cert / 1 out of scope (genus-0 image), Trager 12 / 3.
- Suites: bertrand_mumford (55), bertrand_hermite_torsion (80), bertrand_integrate (71 -> 81), bertrand_vs_trager (27), coverage gate; valgrind: no leaks beyond the startup baseline.

# Algebraic curves package, src/alg_curves/ (2026-12-03)

Plan: `ALG_CURVES_PLAN.md`. Papers: `docs/references/alg_curves/`. Docs: `docs/spec/builtins/algebraic-curves.md`.

- [x] Step 0: ALG_CURVES_PLAN.md; 19 papers downloaded, 5 MANUAL (Hess 2002, Poteaux-Rybowicz 2012, Simon 2005, Tretkoff 1984, Sendra book)
- [x] W0 v0.6975: AlgebraicCurve object, cache, property registry, ac_bpoly, ac_perm, AlgebraicCurveQ, HomogenizeCurve
- [x] W1 v0.6976: NewtonPolygon, PuiseuxSeries, AlgebraicCurveSingularities, AlgebraicCurveGenus (Method RiemannHurwitz/Plucker heads)
- [ ] PuiseuxSeries at an irrational algebraic x0 (embedding choice); "Branches" -> All conjugate expansion
- [x] W2 v0.6977: IntegralBasis, HolomorphicDifferentials, CurveDivisor, RiemannRochBasis, AlgebraicCurveIntersections
- [ ] Genus-0 parametrization without a small rational place (four-leaved rose: rational points of large height, 4-branch singular point): anticanonical divisor (van Hoeij 1997) / places at individual branches
- [ ] WeierstrassForm: minimise the model (u -> u/l^2, v -> v/l^3)
- [ ] Divisors at algebraic (non-rational) points and at individual branches of multi-branch singular points
- [x] W3 v0.6978: AlgebraicCurveParametrization (rational place), AlgebraicCurveImplicitization, WeierstrassForm, JInvariant, HyperellipticCurveQ, HyperellipticForm
- [x] W4 v0.6979: MonodromyGroup, HomologyBasis, PeriodMatrix (+RiemannMatrix), SiegelReduce, SiegelTheta, AbelMap
- [ ] MonodromyGroup: monodromy at infinity in the output; certified (Kranich) continuation instead of the separation heuristic
- [x] W5 v0.6980: PeriodMatrix double fast path + edge memo + GL cache (25-77x); timing baseline in ALG_CURVES_PLAN.md
- [ ] benchmarks/<n>-alg-curves with external reference columns (Sage RiemannSurface / Singular integralbasis)
- [ ] Extension -> (curves over number fields)

## Stress test + shootout vs AXIOM / FriCAS / Pari (benchmark 268)

`benchmarks/268-alg-curves-shootout/`: one corpus (families: smooth, hyperelliptic, superelliptic,
singular, Newton-polygon/Baker, classic, non-monic), one driver per system, one join.
- [x] corpus.py (deterministic, seeded) -> corpus.jsonl (180 cases)
- [x] Mathilda driver (.m, per-test TimeConstrained)
- [x] FriCAS: AlgebraicFunctionField genus + integralBasis (monic model w = lc y; module equality refereed by Pari)
- [x] AXIOM: PAFF genus (blow-ups), singularPoints (degree-weighted), l(kP) via lBasis, intersectionDivisor
- [x] Pari: ellfromeqn j, ellj(tau), period lattice, ellpointtoz vs AbelMap, genus2igusa vs theta invariants,
      resultant multiplicities, local monodromy by root tracking (+ numerical genus)
- [x] fuzz: 198 malformed / degenerate / extreme inputs, one process each; leak checks for every new path
- [x] fixes (ALG_CURVES_PLAN.md section 6): genus ~n^8 (irrpolyq), monodromy loop start, 30-digit quadrature,
      WorkingPrecision -> Precision, Delaunay robustness, intersection resultant shortcut, RR incremental echelon,
      parametrization parameter capture, implicitization validation, SiegelReduce check, point-free JInvariant,
      messages, noise trimming
- [ ] near-node branch points (10^-12 apart): multiprecision continuation fallback
- [ ] KERNEL LEAK (pre-existing at v0.6980, found by `leaks --atExit` on alg_curves_ff_tests): the sequence
      `AlgebraicCurveIntersections[x^5+y^5-1, {x,y}, x^3 y+y^3+x]`;
      `AlgebraicCurveIntersections[AlgebraicCurve[x^4+y^4-1, {x,y}], x^4-y^4-x y]`;
      `AlgebraicCurveIntersections[AlgebraicCurve[x^9+y^9-1, {x,y}], x^9-y^9-x y-1]` leaks 8 blocks (320 B); no pair
      of them does. Leaked nodes are allocated inside builtin_root (root.c:159-160 subst_slot1/Exponent, :277
      root_numericalize, :284 Times) while sing_point_expr evaluates Root[...] coordinates. Disabling the
      g_rnum_cache memo raises it to 142 blocks but keeps the order dependence, so the state is in another cache
      (qqbar / q2e / wlroots in flint_qqbar.c?) and the bug is an unreleased reference on the Root numerics path.
      The per-evaluation ledger checks (assert_eval_leak_free) do not see it.

## Future work: gaps against Magma (ALG_CURVES_PLAN.md section 7)

- [ ] W6 curves over finite fields: Modulus/GF(q), places by degree, ZetaFunction/LPolynomial, class number, Hasse-Witt
- [ ] W7 linear equivalence: single-branch and algebraic places, IsPrincipal, Weierstrass places, divisor AbelMap
- [ ] W8 canonical geometry: CanonicalMap/Image, gonal maps g <= 6, plane models, Dixmier-Ohno invariants
- [ ] W9 maps and automorphisms: AutomorphismGroup, IsIsomorphic, CurveQuotient, period-matrix certificate
- [ ] W10 space curves (ideals), Flexes, TangentCone, LogCanonicalThreshold, Extension -> K
- [ ] W11 superelliptic double-exponential periods, multiprecision continuation

## Found while writing the docs pages and tutorial (v0.6982), not yet fixed

- [ ] MonodromyGroup refuses genus 0 (`::genus`): monodromy is defined there; riemann_compute requires g >= 1 for all its users
- [ ] HomogenizeCurve on a projective curve silently re-homogenises the z = 1 chart (renames z); a message would be clearer
- [ ] a method head with a conflicting Method option (AlgebraicCurveGenus`RiemannHurwitz[c, Method -> "Plucker"]) ignores it silently
- [ ] HyperellipticForm on a genus-0 curve says "not hyperelliptic" without naming the genus
- [ ] KERNEL: `x^3 (x + O[x]^6)` stays unevaluated (SeriesData times a monomial), so Series[f /. y -> puiseux, {x, 0, 8}] gives O[x]^6
- [ ] KERNEL: KleinInvariantJ does not evaluate on numeric input; PermutationProduct stays unevaluated

# Nested radicals in Integrate (2026-12-01)

- [x] v0.6939 the pseudo-elliptic cascade gate examines the outermost radicals only
- [x] v0.6940-41 Method -> "Trager" unnests (src/internal/algebraic/Unnest.m): 0 -> 141 of the 157-case probe
- [x] v0.6945 nested-radical Trager stage "16a" before ParallelMixedTower: Automatic 123 -> 141, 0 lost
- [ ] the 16 still undecided: a minimal-polynomial classifier (denest when P(x, y) factors; swap the variable when the
      curve is quadratic in x or x^k) -- nested_13 i-v, nested_17 ii/iv, nested_19 vi/viii, nested_11 i/ii,
      euler_6 iii-n3; inverse_function_2 iii/iv and chebychev_2 i/ii are general curves (W9)
- [ ] nested_14 iii: Automatic's answer grew 188 -> 306 leaves at v0.6945 (ParallelMixedSpecial answered later before);
      include that stage in the 16a smaller-answer race, or a presentation pass
- [ ] integrate_symmetry_tests fails at v0.6944 and v0.6945 (independent of the nested work):
      "Integrate[UnitTriangle[x] Cos[x], {x, -2, 2}] leaks 8 bytes over 4 evaluations"

# Simplify testbed, benchmark 267: ranked classes (2026-11-30)

`Simplify[D[F, x] - f]` over every answer in benchmarks 256-266 (37 690 cases). Baseline
v0.6923: ZERO 31 388 / 37 134, RESIDUE 3 503, TIMEOUT 2 398, UNSOUND 0.
`benchmarks/267-simplify-residuals/REPORT.md` has the 113 classes, with oracles and time sinks.

- [x] v0.6924 Internal`SimplifyStats + harness + baseline
- [x] v0.6925 RootSum rational trace over any coefficients; 2F1(a, b; b + 1); SinIntegral/Sinc;
      Log over content; Euler kernels (823 RESIDUE -> ZERO on the 4 032 rerun; ratchet clean)
- [x] Full rerun at v0.6925 and a fresh triage (REPORT.md diff is the progress): ZERO 32 928
- [x] v0.6933 transcendental atoms as indeterminates over the radical function field (158 zeros)
- [x] v0.6934 FLINT gcd takes kernels of the variable beside it (TIMEOUT:Trig root cause: Together
      of the tan-elem-15 residual 10 s -> 0.6 ms); false 0 from E^(I Pi/8) as a free atom (pre-existing
      UNSOUND, Axiom's Sqrt[1 + Log[x]]/(x + x Log[x]^2)); v0.6933's atom decider moved after the cheap
      stages + dependent-exponential gate (it cost 0.3-10 s on residuals they decide in ms). LESSON:
      ratchet over the broad key set, not only the class the fix targets.
- [x] v0.6935 zero factor: Simplify was not idempotent on 314/1 940 RESIDUE (173 of the 210 still
      open are a product with a sum factor that only the head-of-chain deciders see as 0); each factor
      bounded by max(1 s, time already spent) -- unbounded it turned 0.7 s into a 30 s timeout
- [x] v0.6936 $ruSimplify latch: a TimeConstrained abort during the first install left the helper
      undefined for the whole batch (18-23 answers with a raw $ruSimplify[...], batch-order dependent)
- [x] v0.6937 TC unwind counters: 3 FriCAS zeros lost in the v0.6936 full run were batch-order
      dependent -- a preceding siglongjmp timeout left trig_canon's suppress counter at 1 (Cos[x] Sec[x]
      unevaluated for the session); also simp_log_depth, sign bridge, match_recursion_depth (+14 per
      unwind), Trace suppression, Factor heuristic/split depths. Method: lldb dump of every data symbol
      at exit, poisoned vs clean, diffed BY ADDRESS (statics share names).
- [x] v0.6942 Root constants / rational-angle trig constants / shifted kernels: a bare constant Root asks the
      constant-field pre-pass for its decision (zero-only: its rewrite lost 4 zeros); Log atoms are
      indeterminates of it, also inside a radicand; Root order decided by exact qqbar comparisons where balls
      tie (pure-imaginary roots); Cos[Pi/7]-type constants read as algebraic numbers (ConstantFieldTrig,
      zero-only); Tan[1 + x] kernels decided after x -> x - s by a bounded Simplify of the shifted form
      (TrigRationalShifted, zero-only, only when the shift leaves every trig argument k x + rational angle).
      Estimated full testbed: ZERO 33 420 -> 34 140, RESIDUE 1 733 -> 1 374, TIMEOUT 2 112 -> 1 769, CPU
      25 196 -> 21 307 s, 2 zeros lost at the 10 s edge, no UNSOUND. LESSONS: a mapped-back non-zero form
      stands in for the bottom-up search (2 zeros lost) -- deciders added mid-chain take only 0; the
      constant-field tower is slow on flat constants (8.7 s) -- keep it to nested/Root inputs; an unbounded
      stage call inside a new path (trig-rational on E^(I x) beside Tanh[x], 20 s) must go through the
      bounded Simplify instead.
- [x] v0.6943 Mixed shifts (Tan[1 + x] beside Sec[2 + x]): rational phases over fresh W = E^(I c0),
      V = E^c0 (independent by Lindemann-Weierstrass); bench 259 residual 15 s -> 0.02 s.
- [x] v0.6944 Atom inside a radicand beside flat constants (radical field alone; 330 bench-261 zeros an
      intermediate build had and v0.6942 lost when it restored the gate); v0.6942's atom retry of the
      constant field limited to the top level (sub-nodes 0.5 s -> 5.8 s). Full run: ZERO 34 186, RESIDUE
      1 331, TIMEOUT 1 766, CPU 20 846 s, no UNSOUND. Campaign write-up: SIMPLIFY_IMPROVEMENTS.md.
      LESSONS: a helper may run at the top AND on every node -- give expensive deciders a node entry point;
      ratchet against the best earlier run, not only the last.
- [ ] Batch-order: 3834f3432245c65f / 30f47f4f0e065bf2 (tan-elem) non-zero in one rerun batch, 0 alone.
- [ ] RESIDUE:SF -- separate phase (SF family tables, not field construction).
- [ ] Nested symbolic radicals from FriCAS ArcTan answers (Sqrt[9 + 3 Sqrt[3] Sqrt[3 + Log[x]]]):
      the half-angle ArcTan identity; TIMEOUT:Log+R4++cflat.
- [ ] Unregistered guards outside Simplify's reach not audited (dsolve_cv_active, dsolve_nh_vop_active,
      gf_force_modular_depth, ...): same class; a tool listing `static int *depth*/*active*` globals
      without a tc_register_unwind_counter would make it a gate.
- [ ] Power::infy still reachable inside the dispatch: v0.6925 got 491614788e608926's 0 through a 1/0
- [ ] Idempotence remainder: 28 Plus results and 9 others reach 0 under a second Simplify.
- [ ] sum_product_families_tests JacobiSymbol oracle: Simplify[diff] non-idempotent (Plus form);
      passed in the 2026-12-01 unit tier -- intermittent, recheck.
- [ ] TIMEOUT:Root (537). Root[...] constants beside radicals of an exponential. The time sinks
      are TrigRationalTop/PipelineGeneral and BottomUpTop/DispatchRadicalRational, and
      ConstantFieldReduce reaches 0 on part of the sample. Hypothesis: the constant-field
      pre-pass does not take Root objects as generators.
- [ ] TIMEOUT:Trig (405). TogetherExtension is the sink for 130 of them; TrigRationalTop
      hangs on trig of x^2 beside E^x (tan-elem-15). Needs a cheap structural reject first.
- [ ] TIMEOUT:Log+R2+cnest (265) / Log+R4++cflat (207). The TogetherExtension and
      ConstantFieldPre sinks decline after spending the budget.
- [ ] RESIDUE:SF (921, after the 2F1 fix). Re-triage; elliptic answers in particular.
- [ ] RESIDUE:RootSum (remaining). Bodies past the dense-size bound; Log bodies.
- [x] Message leak: Power::infy / Infinity::indet printed from inside Simplify on 2F1
      residuals (v0.6926).

# Benchmark 265 follow-up: the 116 GeneralisedGoursat answers that were "unverified" (2026-11-29)

Diagnosis: on v0.6914, 98/116 verify. In the other 18, PossibleZeroQ is fast (<1 s); the time
goes to D[F, x], where the RootSum Lagrange closed form spends 20-60 s in Together over
Q(Sqrt[7], Sqrt[-11-4 Sqrt[7]])(Sqrt[q(x)]). Plus 3 hangs of N[residual, 30]. The user chose
the number-field engine route. Plan: ~/.claude/plans/in-benchmark-265-we-sleepy-octopus-*.md.

- [x] P1 RootSum Lagrange (src/root.c rootsum_try_lagrange): pull the root-free factor out of
  the body before a = N d' mod d (klein-022 remainder 11.8 s -> 0.25 s, identical result). v0.6920.
- [x] P2 Lagrange closed form A(rho)/d(rho) evaluated in the radical function field
  K(x)[S]/(S^2 - q) via nfrat (nr_setup_field / nfrat_radical_normal_form), not by generic
  Together on substituted nested radicals (the final Together is 19-60 s; result is 106 leaves).
  v0.6921: K from simp_constfield (cf_field_build), a(#) by nfrat_canonical_in; klein-022 D
  14.7 s -> 0.17 s, 106 leaves, D[F,x]-f 0.25 s.
- [~] P3 (set aside 2026-11-30: no measured cost left after v0.6921/v0.6923; ratcanon spends 9 s
  then declines on klein-022's Together input, but no cheap pre-test predicts the decline) ratcanon: decline BEFORE the free-ring combine when a radical relation still contains a
  radical (nested constant). Today flint_tower_reduce combines the whole fraction and then
  throws it away (62 s -> 19 s with MATHILDA_RATCANON=off on the final Together).
- [x] P4 (v0.6923, in the RootSum engine rather than Together: plain algebraic constants beside a
  radical of x take the field path; D over the 116 answers 733 s -> 155 s) Together default path for nested constants + a symbolic radical: find the remaining
  cost and route it through nfrat (rat.c:1845 gate), keeping the reference output form.
  Finding (v0.6921): lifting the gate gives nfrat_radical_kernels (h a free kernel, no h^2 = R),
  0.12 s but 966 leaves vs the default 106 -- the gate must not simply be lifted.
- [x] P5 (v0.6922: eigenvalue set shared by every Root[p, k]; 7.2 s -> 0.17 s) PossibleZeroQ RootSum sampling: isolate all roots once (pzq_expand_rootsum, root.c
  numeric RootSum), not d separate Root[p, k] isolations (32 roots at 30 digits took 9.9 s).
- [ ] P6 N[residual, 30] hang at one point (3 cbrt-symmetric cases; 0``18985 at the other point).
- [ ] P7 crosscheck.py XC_TMPL: residual computed once, CPU-time budgets, timings in the detail.
- [ ] P8 Tests, gates, A/B corpora (Together/ratfun/nfrat suites, trager/bronstein/goursat,
  RootSum), the 265 rerun, docs, changelog, and one version bump per fix.

# Trager over a general number field of constants (2026-11-29)

Goal: `Integrate[f, x, Method -> "Trager"]` with constants that are nested radicals,
Root objects or AlgebraicNumbers (the reported example: y^2 = x^3 - 30x - 56 over
Q(Sqrt[2], Sqrt[1 + Sqrt[2]], Sqrt[23 + 17 Sqrt[2]], Sqrt[82 + 58 Sqrt[2]]) = Q(Sqrt[1 + Sqrt[2]])).
Refusal was Validate.m `Trager:algebraic-constant`.

Design (reuse, no new C):
- [x] The Phase 4.3 layer already does K-arithmetic for radicals of rationals: the constants
  are atoms, `gfConstField` takes a primitive element (ToNumberField = flint_qqbar
  `to_number_field_common`, certified), `kc`/`rc` reduce modulo its minimal polynomial (FLINT
  nf kernels / nfrat Together), `gfConstImage` reduces mod p at a degree-1 prime. Generalise the
  ATOM, not the layer: `tragerConstAtomQ` (radical of an exact algebraic, a declared Root),
  under the flag `tragerGeneralConstants` so the radical-of-rational path is byte-identical.
- [x] Constants.m `prepareConstantField`: atoms inner-first, greedy generators by field degree
  (ToNumberField), dependent atoms expressed in gamma (qqbar + RootReduce check) and read back in
  the tower basis of the generators. AlgebraicNumber -> polynomial in its generator.
- [x] Read-back in the tower basis (`constFieldRender`, `constFieldReadback`), not gamma^k.
- [x] Exact atom lookup (`Replace`, not `ReplaceAll`: Sqrt[2] -> P(g) inside Sqrt[1 + Sqrt[2]]
  left Sqrt[g^2]).
- [x] Orbit fields by Trager's norm over K0's generator (`primitiveFieldByNormK0`; qqbar's
  compositum generator had 72-digit minpoly coefficients, 15 ms per kc).
- [x] Field of all residues by primitive elements over K0 (`residueFieldTowerK0`), constants
  carried through `constBase`; orbits first in the general case (`basisFirst = False`).
- [x] Norm for root isolation in one resultant over K0 (`gaussianRootObjects`).
- [x] Presentation: rational content out of constant radicals (`constRadicalTidy`, verified).
- [x] Tests `tests/test_trager_numberfield.c`; regression: trager/bronstein suites, the 378-case
  stress corpus old vs new (same verdicts).

Review: example 2.6 s (was a refusal), PZQ True, numeric 0 to 30 digits at x = 7/3 and
-1/2 + 2 I. Limits: Q(i) with a nested radical -> degree-16 orbit fields, ~70 s
(expression-level reduction modulo mu, the next target); Bronstein still refuses.

# Bug campaign from the docs-site review (started 2026-11-28)

Source: the 2026-11-28 docs pass (216 builtin pages + 32 Integrate-method tutorials). Every
item was reproduced on HEAD v0.6767. User directive: fix each one in a fully general,
algorithmic way, with no patches. Not bugs, because the ground truth agrees: BitShiftRight on
negatives, Permute-with-group order, Out/% in pipe mode.

Workers: one worktree each, disjoint files, commits with no bump. The lead integrates
serially (bump +0.0001, tag, changelog). Brief: scratchpad CAMPAIGN_BRIEF.md.

- [ ] W1 Definite-integral convergence soundness (one shared certificate, used by every
  closed-form definite method):
  - SinPowerMonomial `Sin[x]/x^3` → -Pi/4 (it diverges);
  - RationalLog `Log[x]/(x+1)` on [0,∞) → -Pi^2/6 (it diverges);
  - TrigPower `Sin^(-3/2) Cos` on [0,π] → 0 (it diverges);
  - IntegralRepresentation `E^-x BesselJ[-7/5,x]` (it diverges);
  - MeijerConvolution: the Bessel scale sign is never checked;
  - OscillatoryPower: the condition `-I > 0`;
  - Beta: the 67 s grind when the assumptions exclude the strip;
  - RationalLog: slope≠1 linear factors; MeijerConvolution: squared kernels and unreduced G.
- [ ] W2 Table soundness: GR 2.621.1 is wrong on (π,3π/2); CRC 181 is wrong for x<-2. Make the
  table self-check sample every real component and period (negative x included). Check the
  Trager (x^2)^(1/3) vs x^(2/3) branch.
- [ ] W3a Trig antiderivatives:
  - TrigExpand inside denominators;
  - the Automatic `Sin^2/(1+Sin^2)` answer jumps by π;
  - Weierstrass: no continuity correction with symbolic coefficients; `Tan/(1+Tan)` jump;
  - the `Piecewise::pairs` leak;
  - `x^3/Sqrt[2+x^6]` takes 2 s.
- [ ] W3b Definite core:
  - `Sqrt[1-Cos[x]]` → Indeterminate, and NewtonLeibniz accepts a non-finite antiderivative;
  - an endpoint at a Weierstrass pole;
  - `Refine[0^(1+n), n>-1]` and `Limit[x^(1+n), x->0]`;
  - PV `Re[...]` wrapping; `FullSimplify[2 (ArcTan[1/2]+ArcTan[2])]`;
  - King: non-constant reflected sum, and the x g(x) form when pinned;
  - the has_undef guard skips pinned methods;
  - Piecewise: `Abs[Abs[x]-1]`, and UnitBox when pinned;
  - Symmetry: the odd rule needs the half integral.
- [ ] W4a Integrate dispatch and stages:
  - definite-only Methods fall through to Roach on indefinite integrals;
  - PolyLogLadder: the unscoped `t`, and `$RecursionLimit` on `Log[x]/(x-c)`;
  - the `CoefficientList::poly` leak (cherry);
  - DerivativeDivides: the budget setter is never called, and its outputs are unsimplified;
  - Undefined: an unevaluated integral counted as a close;
  - ParallelMixedSpecial: a Block before the package load;
  - PMT: the unused Verify option and its stale docstring;
  - QuadraticRadicals: `Sqrt[1]` inside a RootSum.
- [ ] W4b Families:
  - FeynmanParameter (Frullani): factored numerators, and sampling under assumptions;
  - SeriesExpansion: symbolic constant factors;
  - BronsteinRational: the smallest splitting field (F18), `Sqrt[Root^2]`, the invalid
    sub-option message;
  - Holonomic: -J0 instead of the J1 basis.
- [ ] W5 Non-Integrate kernel:
  - `-Overflow[]` sign;
  - Permute with named groups;
  - WeierstrassInvariants: the closed form for the equianharmonic lattice, and the
    numeric g2 noise;
  - InverseFunction: named inverses and the derivative rule;
  - DaubechiesWavelet[1] phi;
  - exact Eigensystem simplification;
  - LinearModelFit with symbolic data;
  - LinearSolveFunction "ConditionNumber" for exact matrices;
  - the FormatValues display.
- [ ] W6 Docs and tooling (lead):
  - 17 drifted tutorials;
  - `verify_tutorial.py`: multi-line In, and a make target;
  - the `_split_call` `(*`-in-string split;
  - stale doc comments and spec items listed in the agent reports.

# GeneralisedGoursat: rewrite of the Goursat method as a .m package (started 2026-11-26)

Plan: `~/.claude/plans/let-s-plan-a-complete-nifty-charm-*.md`. Port of the sympy reference
`goursat.py` (research dir `~/Documents/Research/post_phd_research/algebraic_integration/goursat/`)
into `src/internal/goursat/*.m`, Method -> "GeneralisedGoursat"; the C GoursatAlgebraic stays
for comparison until parity, then cascade stage 17 swaps.

- [x] Phase 0: corpora export (`tools/goursat/export_corpora.py` -> `tests/data/generalised_goursat/*.m`,
  1,183 cases) + sympy timing (`tools/goursat/bench_sympy.py`) + Mathilda runner
  (`tools/goursat/bench_generalised_goursat.m`) + joiner/report (`tools/goursat/compare.py` -> REPORT.md)
- [x] Phase 1-4: Common/RatInt/Hermite/Sqrt/Cbrt/Qrt ported; examples + unit corpora agree with sympy
- [x] Exact verifier (`goursat/Verify.m`): vector arithmetic in Q(t)[y]/(y^n-R), RootSum derivative
  by Newton power sums, companion-matrix trace for nested sums
- [x] Core fix: RootSum applied its summand into nested slot functions (src/root.c subst_slot1)
- [ ] Phase 6: cubic-field reduction (CubicField.m) closes + verifies; timing
- [ ] Phase 5: C wiring (Method -> "GeneralisedGoursat", Integrate`GeneralisedGoursat, lazy load, budget,
  not-elementary protocol)
- [ ] Unit suite tests/test_integrate_generalised_goursat.c; stress suite tests/test_generalised_goursat_stress.c
- [ ] Phase 7: all corpora 0 WRONG/ERROR; sympy timing comparison (quiet machine); C comparison column
- [ ] Docs (calculus.md, changelog 2026-11-23), version bump + tag
- [ ] Parity review with the user, then the stage-17 swap
- [ ] New benchmark from the Goursat stress corpora (benchmarks/, .m/.py pair, joined report),
  replacing the ad-hoc tools/goursat runner as the timing record
- [ ] Remove the workaround layers below from goursat/*.m once each core fix lands (the port
  is 955 code lines vs goursat.py's 653; ~300 of the excess are these workarounds)

### Core deficiencies found by the GeneralisedGoursat port (follow up in agents AFTER Goursat)
- [x] **Integrate over one Root coefficient hung** (BronsteinRational log part treated the Root as
  transcendental; Bezout inverse blew up): merged `intrat_log_part_core_root`, native number-field
  gcd/division. 60 s -> 0.17 s. Predated the intrat merge.
- [x] MERGED: native number-field engine src/poly/nfrat.c (repro 8.3 s -> 10 ms, 52 leaves; root cause
  ratcanon's I relation written `I^2 + 1` = 0); Apart dependent-radical Indeterminate fixed; Gaussian
  Factor in 3+ vars; probe tools/probe_together_cancel_numberfield.m. Goursat literature verify
  13.6 -> 0.11 s; Goursat unit suite 93 s (passes). Open: native Apart over K (5-20x slow, timeouts);
  symbolic radicands Sqrt[k-1] (linear-radicand substitution broke Integrate consumers -- audit);
  plain rational Cancel structure vs the reference; Factor over Root fields splitting.
- [x] **Together over Q(I, Sqrt[3]) 220x slower than the reference, 431 vs 63 leaves; with
  Extension -> Automatic a spurious Power::infy (1/0)** -- fixed (above); repro
  tests/data/generalised_goursat/repro/together_slow_qi_sqrt3.m. Also probes Cancel, Apart, Factor
  over number fields. NOTE: the reference keeps Root powers and numeric algebraic denominators
  unreduced in Together/Cancel+Extension -- Mathilda matches; not a defect.
- [x] Rational-integrator full review (tasks/intrat_review.md, 26 findings) + benchmarks/266-rational-integration
  (389 cases, `make bench-integrate-rational`): merged. Fixed 17 wrong answers (sign test lost integers
  > 2^63, so a positive discriminant took the complex branch; constants like 3 - 2 Sqrt[2] unsigned),
  silently dropped RootSum terms, an inexact exact-division, an exponential subresultant chain
  (new native intrat_subres.c: Czichowski deg 14 18.9 s -> 0.03 s), bloated rational parts
  (1/(x^2+1)^8 195 -> 52 leaves). 389/389 verify; median time 0.05-0.31x the reference.
- [ ] NEXT (after the Together/number-field agent lands, reusing its engine): the whole log part over
  ONE number field built from every algebraic constant of the integrand (subsumes
  intrat_log_part_core_root and the old slow chain for parameter/algebraic coefficients). Remaining
  review gaps: stress-019 (deg 20) 3.9 s vs 0.49 s; full partial fractions + ~5x refactoring before
  the log part; real-form failure discards all log parts; Hermite and ArcTan recursion via the
  evaluator; quadratic Hermite, Horowitz-Ostrogradsky, Czichowski, general LogToReal missing.
- [x] benchmarks/265-goursat-stress built (1183 cases, tools/goursat/goursat_stress.py); correctness pass done
  on the pre-fix binary. 26 wrong runs / 17 cases. GeneralisedGoursat's 2 re-verified CORRECT on the
  current binary. [ ] Timed baseline on a quiet machine. [x] Correctness rerun 2026-11-27 (1183 cases, 157 min): 1 WRONG (GG psqrt-001), a false verdict from the N branch-cut bug; re-judged VERIFIED on the merged binary (0.30 s, 0.04x goursat.py) -> 0 wrong. Automatic UNEVAL on it (10.3 s): closes at the stage-17 swap.
- [x] PERF merged (perf_pzq_elliptic.patch: zt_elliptic_pretest atom abstraction, Num reads elliptic once, FixBranch once/sample; 21 s -> 1.2 s, suite 86 s). [x] (merged elliptic_cut.patch: exact side via qqbar (nbc_elliptic), cut-aware Carlson F/E/Pi; 120 ms -> 0.19 ms machine, 85 s -> 10 ms at 300 digits; open: y on cut with non-conjugate x still Arb quadrature ~1 s at 300 bits; JacobiZeta not implemented; GCC -Wstringop-overread false positive in nb_jac_scd) EllipticPi ON ITS CUT differs across precisions (3/10: 30d 0.46-1.49I vs 40d -0.35+1.52I) + slow Arb quadrature fallback; wrong-candidate rejection 12 s (agent running). Was: parallelmixedspecial_tests 90 -> 112 s alone (120 s alarm) after the branch-soundness
  merge. Integrate`ParallelMixedSpecial[1/((x-3)Sqrt[1+x^3]), x] 21 s (x-2: 0.7 s); PZQ on its EllipticPi
  answer 7.4 s; machine EllipticPi 1.6 ms/call (EllipticF 67 us). Keep soundness; cut redundant certificates.
- [ ] RETIRE GoursatAlgebraic (decided order 2026-11-27): (1) parametric k-family closes in GG (C 0.19 s, GG UNEVAL 31 s);
  (2) cbrt third-kind speed (2-4t)/((1-4t)(t(1-t)(1-3t))^(1/3)) GG 4.46 s vs C 0.08 s [agent running on 1+2];
  (3) swap stage 17 -> GG, rerun default-cascade suites + shootouts; (4) delete integrate_goursat.c in a separate commit.
  Benchmark 265: C closes 275, GG 874, none C-only. C's own 48 test integrands: GG matches all but the k-family, +1 closed form.
- [ ] GG vs Trager comparison PDF: tools/goursat/compare_pdf.py (new); run in scratchpad b265_gt (goursat_stress.py now accepts --methods Trager/TragerKauers/Bronstein).
- [x] GG pseudoelliptic-sqrt-001 'wrong' was a FALSE verdict from N (merged n_branchcut_straddle.patch: exact principal side for a cut argument whose Im cancels exactly; PZQ True, 10.6->4.3 s). (a) below is NOT a wrong answer; size fixed by intrat_realform_complex.patch (merged: complex field -> complex Log form, no cubic/quartic ToRadicals; rho 1515->358 leaves; GG case 0.33 s). Original notes:
  (a) Integrate[rho, u, Method->"BronsteinRational"] default RealForm on a COMPLEX-coefficient rational
      ((4+2Sqrt2)u^2/((3+2Sqrt2)(I+5u^2+5I u^4+u^6))) returns a branch-wrong Ferrari/Cardano form
      (RealForm->None is right); (b) N/PossibleZeroQ evaluate an exact branch-cut argument whose Im
      cancels exactly (Sqrt[-1/8 written via casus irreducibilis]) on the side rounding picks: machine N
      non-principal, N[.,30] 0.*^-30, PZQ certified the wrong (a) answer. Merge both, re-verify case.
- [x] (merged 2026-11-27, goursat_branch_fix.patch: complex-plane certificate in C Goursat, CubicBranchFactor in ParallelMixedSpecial, stratified complex PZQ screen, Gamma[a,z] large-|z| asymptotic; open: GG pseudoelliptic-sqrt-001 wrong, pre-existing) WRONG ANSWERS in shipped default Integrate: C GoursatAlgebraic order-3 nested
  radical Sqrt[64/(x-a)^6 + 8/(x-a)^3] (6 cases), sqrt-klein-005, and the 8 Sqrt[2]-coefficient
  pseudoelliptic-sqrt cases that Automatic returns; elliptic-residual EllipticF[ArcSin[Sqrt[-2/(-3+x)]], 3]
  (s7 sqrt-nonelementary-008).
- [x] Bronstein ch.2 algorithms merged (src/calculus/intrat_alg.c): quadratic Hermite, Horowitz-
  Ostrogradsky, native Mack, Rothstein-Trager, Czichowski (gb_flint), general LogToReal; Method
  sub-options "Hermite"/"LogPart"/"RealForm"; defaults chosen by a 36-config grid on 423 cases.
- [ ] Export nfrat's K[x] gcd/xgcd/divrem so the native ch.2 routines and the "whole log part over one
  number field" work run over number fields.
- Package after the merges: symRadK, cramer/gaussSolve removed (gK = Cancel[Together, Ext]; linSolve =
  LinearSolve); ratInt uses Integrate over number fields again (cubic-field elementary part now
  closes and verifies). Open: LinearSolve's equivalent-but-unrationalised coefficients make one
  literature verify 0.14 -> 13.6 s (waits on the Together fix); 1/(t^3+t+1)^(1/3) second level still
  exhausts the 10 s cubic-field budget (explicit conjugates of Log/ArcTan pieces, 2-5 s each) --
  re-time on a quiet machine; unit suite over its 120 s alarm until both land.
- [x] **Together/Cancel cannot reduce roots of -1** (merged: ratcanon/algfield dependent-radical gate; cyclotomic generators): `Solve[t^2 - t + 1 == 0]` gives `(-1)^(1/3)`,
  and `Cancel[Together[e], Extension -> Automatic]` does not use its minimal polynomial
  (z^2 - z + 1), so expressions over it never canonicalise (wrong zero tests). Workaround:
  goursat/Common.m quadRoots.
- [x] ~~PossibleZeroQ false positive~~ -- NOT a bug (agent, 2026-11-27): D[P,m] - rho IS zero; the
  apparent -0.157 was N losing every digit silently (10^160 coefficients cancel; true value only
  above ~600 bits, which PossibleZeroQ reaches). The numeric "veto" built on it was wrong twice over.
- [ ] **N: N::meprec consistency.** Design (user): N works at the requested precision, may use up to
  $MaxExtraPrecision extra, and has NO significance arithmetic. On the repro the cancellation needs
  ~180 extra digits (> 50), so N cannot be right; it emits N::meprec at 400 digits but returns -0.157
  silently at 30. Agent: find the existing mechanism behind meprec and why it fires at one precision
  only; fix within it, or report options if detection is impossible without significance arithmetic.
  Lesson: a low-precision N is never a counter-witness against PossibleZeroQ. Every "numerically
  wrong" cubic-field diagnosis must be re-checked at high precision.
- [ ] PossibleZeroQ efficiency: the ladder is fixed {53, 200, 500, 1000} (src/zero_test.c:88), only
  the threshold uses magnitude_scale; start at ~log2(scale) + 53 bits to skip rungs that cannot
  decide (the 10^160 case wastes 53/200/500). Sound already -- speed only. After the N fix.
- [x] Integrate over Root[f,k] coefficients (merged from agent worktree, src/calculus/intrat.c): answer was
  never wrong; Root powers now reduced mod the minimal polynomial (leaf 29273 -> 193) and the
  discriminant sign decided, so a real ArcTanh replaces an ArcTan of an imaginary argument. Goursat
  CubicField.m's "no Integrate over Root" restriction rested on the N artifact: revisit after merges.
- [x] LinearSolve/Inverse/Det over Q(algebraic numbers): >20 s -> 2.6 ms (merged: flint_qqbar alg_mat_*)
- [x] PolynomialRemainder with Root coefficients: >60 s -> 11 ms (merged: poly.c exact field zero test)
- [x] Extension -> Automatic with a symbolic radicand: 17 s -> 0.01-0.05 s (merged: new src/poly/symrad.c)
- [x] Together/Cancel over Q(I, Sqrt[3], 2^(1/3)): first call 5 s -> 0.1 s (merged: kf_number_field_common)
- [ ] Remaining: Together[e, Extension -> Automatic] on large MULTIVARIATE sums over a number field
  (24k-leaf over Q(I, Sqrt[3])(k, z): 2.2 s; with generators as symbols 0.04 s) -- native nf engine
  is univariate only; needs generator-as-symbol + reduce mod minpoly + modular field gcd.
- [ ] Remaining: polynomial division by a divisor with an IRRATIONAL leading coefficient and heavy Root
  coefficients still per-step Together; RowReduce of a singular radical matrix still the 2 s path.
- [ ] N hits $MaxExtraPrecision on exact zeros of algebraic numbers and returns large values.
- [x] RootSum substituted its root into nested slot functions (fixed, src/root.c).

# Builtin audit campaign: 2,475 findings from review/report.html (started 2026-11-23)

The plan is in `~/.claude/plans/nifty-finding-toucan-*.md`. `tools/audit_backlog.py`
re-runs every finding (`review/issues/<Head>.md` -> `review/backlog.json` ->
`review/backlog_status.{json,md}`). Each fix is pinned in `tests/test_audit_<category>.c`
by audit id. Triage on v0.6701: 1,924 SAME, 442 CHANGED (still to adjudicate), 73
LIKELY-FIXED, 26 CRASH, 10 HANG.

- [x] Phase 0: triage harness, live backlog, `tests/test_audit.h` + glob in CMake (v0.6708)
- [x] Wave 1a: `src/checked_alloc.{c,h}`; CompleteGraph#1 StarGraph#1 UnitVector#1 Series#1
  NSeries#1 ComplexExpand#1 (v0.6708)
- [x] Wave 1b-1e (agents): allocation class, recursion class, special-function hangs,
  scoping/Protected (v0.6709-v0.6714); expr_eq / expr_free tail loops (v0.6714, v0.6718)
- [ ] Adjudicate the CHANGED rows against Expected. `tools/audit_backlog.py pinned` records
  FIXED for a changed row pinned by a passing audit test; 138 changed rows without a pin
  remain (v0.6724 run) -- the amber "needs verdict" rows of review/report.html
- [x] Wave 2 (high severity), landed 2026-11-24 after the machine crash (recovery plan in
  `~/.claude/plans/this-machine-crashed-*.md`):
  - [x] S8 numeric order + statistics (v0.6715), certified signs + arithmetic (v0.6716),
    exact linear-algebra decisions S9 (v0.6717)
  - [x] core semantics: #0, capture-avoiding substitution, Break/Continue as unwinds,
    exact integer registers in numeric loops, one level-spec parser (v0.6719)
  - [x] special functions I (v0.6720) and II (v0.6721); numerics/solve/calculus (v0.6722);
    structural + polynomial (v0.6723); ML/image/file I/O/graphics incl. Export GPU probe
    (v0.6725)
  - [x] found on the way: deep head chains in Set/rule scans (v0.6724); nested NSum
    D::ivar flood exposed by D#1 (v0.6726); Solve GCD-substitution leak (v0.6722)
  - Every group was reviewed independently before landing (core semantics and B had
    blockers: Break through predicates, a 115x numeric-loop cliff, SolveAlways {} for a
    true identity, unbounded NMinimize edge value, inexact NRoots split)
- [ ] Wave 2 leftovers: NSum#3 still 1.8622 (expected 1.8941) and NSum#4 spurious ::nnum;
  PrimitiveRoot#1 (factoring p-1 with two 16-digit factors, ~35 s); CirculantGraph#1 needs
  > 2 GB under the harness cap (correct, 22 s); N[MathieuC[MathieuCharacteristicA[..],..], 25]
  stays unevaluated; Reduce leaks 224 B on DiracDelta[Sin[x]]; LegendreQ spurious
  General::ovfl; N[BetaRegularized[3/10, 5/2, 10^9], 20] hangs; 33 recursive `*mentions*`
  walkers left for the recursion sweep (expr_mentions_any is the shared iterative one)
- [x] Wave 3: shared mechanical fixes S11-S14 (Indeterminate/Infinity propagation, arity
  metadata, option validation, level specs) -- landed 2026-11-24 as v0.6727 (S14 level specs,
  exact graph capacities, UnixTime; 36 ids), v0.6728 (S12/S13 declared arity + option checks,
  ~235 heads, SetDelayed-to-Protected $Failed; 205 ids), v0.6729 (S11 Indeterminate/infinity/pole
  mechanism, src/infinity_rules.c; 148 ids), v0.6730 (Total Method option; a v0.6727
  Total::level regression). Full re-run at v0.6729 + re-adjudication of 81 rows whose output
  moved: 0 regressions. Report: 856 fixed / 1619 open (critical 14/0, high 212/2).
  Tooling: a verdict now records the output it judged and goes stale when it moves.
  - Wave 3 leftovers: NumericQ[Infinity] is True (reference False; DirectedInfinity[1] now
    canonicalises, so NumericQ#1 got worse); Limit[Sin[x], x -> Infinity] is Indeterminate
    (reference Interval[{-1, 1}]); 5 + I Infinity keeps the 5 (Plus#2, kept for Mellin-Barnes
    lines); InputForm of a 3-arg Rule/RuleDelayed prints a -> b -> c (Rule#2, RuleDelayed#2);
    Hypergeometric2F1[1,2,3,1], KelvinKei[0, 0.`20], machine EllipticF[Pi/2, 1.];
    HilbertMatrix ignores SetOptions defaults; Dilation still reflects the element;
    PutAppend/Get newline separator; x //= f parse; message gaps (Maximize::ivar,
    MapAt::partw, Module::lvlist, DownValues::sym, Mean::rectn, NLimit options, RotateRight)
  - Adjudication of the 141 unpinned CHANGED rows (2026-11-24): 106 FIXED, 35 still open
    (19 PARTIAL, 11 STILL-BROKEN, 4 FORMAT-ONLY, 1 UNCLEAR->PARTIAL). Report is now 443
    fixed / 2032 open; critical 14/0, high 210/4 (open highs: LegendreQ#1 half-integer
    spurious Im part; the others are in the backlog .md). Shared patterns feeding Wave 3:
    - level specs: a bigint level (10^20, 2^70) and {-Infinity,-1} are rejected with
      ::level in Map/Level/Cases/Count; any integer >= depth must behave like Infinity
      (Map#2, Level#4, Count#2)
    - arity/option messages: MemberQ[]/Count[]/Map[] no ::argx, extra args silently
      accepted (MemberQ#3, Count#3, Map#3, Inner#4 ::argb, Cases#2 ::innf, FreeQ#1
      unknown option, Attributes#2 ::ssle on non-list)
    - Set/SetDelayed on a protected tag returns Null/rhs instead of $Failed (UpTo#2,
      Optional#2, BlankNullSequence#1, Most#1 -- counted FIXED, nothing is stored)
    - integer saturation at 2^61 / Real results in graph flows and cuts (FindMinimumCut#3-4,
      FindMaximumFlow#3, EdgeConnectivity#2); UnixTime[10^30] through a double
    - Abort[] swallowed by FindRoot/NSum/Plot (Abort#3); Interval#1 lower endpoint
    - Expand Modulus/Trig options (Expand#2-3); Unset of a list {p,q}=. (Unset#1)
    - non-finite doubles leaking as inf (BarChart#6, ToNDArray#1 float32)
- [x] Wave 4: medium findings, eight subsystem groups (2026-11-25) -- landed as v0.6734 (graphs,
  linear algebra, ML; 79/83), v0.6735 (special/elementary functions; 76/83), v0.6736 (core eval:
  assignment, rules, scoping, patterns, printing; NumericQ[Infinity] now False; ~90/106), v0.6737
  (structural, lists, associations, packed arrays; 81/93), v0.6738 (arithmetic, comparisons,
  statistics, strings, dates; 54/68), v0.6739 (calculus, solve, series, simplify, numerics; 77/93),
  v0.6740 (images, geometry, graphics; 96/102), v0.6741 (file I/O, control flow, uncategorised;
  52/55), v0.6742 (Manipulate/Animate segfault without a GUI session, pre-existing, exposed by
  v0.6740). Integration fixes: List/LinkedList parity (Reverse atoms, packed Reverse/Partition
  specs -- Partition[Range[8], packed {2}] had become ::ilsmp --, HornerForm and MonomialList of a
  list, MonomialList with a repeated variable read wrongly by the FLINT path), Median's two
  distribution hooks chained. Full audit re-run at v0.6741 + 623 pins + 146 adjudicated (no row
  previously FIXED regressed). Report: 1564 fixed / 911 open; critical 14/0, high 212/2, medium
  858/61, low 480/848.
  - Wave 4 leftovers (medium): Hypergeometric0F1/1F1/2F1 keep their heads (needs the PFQ normal
    form migrated across Simplify/DSolve/Integrate/N); Unevaluated#1/FullForm#2 (Unevaluated
    re-wrap), FullForm#1 (parser builds Rational), Trace#1-3 (collector markers); Tally#2 (tolerant
    hashing), PolynomialMod#4 (Z vs Q division), GroebnerBasis#1 (Gaussian rationals),
    FindClusters#1; QRDecomposition#1, MatrixFunction#1, FindKClique#2, StarGraph#2 VertexLabels;
    GegenbauerC#1, MathieuCPrime#1/#2, BesselJZero#1 arb part; NSum#3, MinimalPolynomial#1,
    FindMinimum#2, NLimit#1, NDSolve#1, WhenEvent#2, SeriesData#3/#5; BigInt calendar years
    (AbsoluteTime#2, DateList#2, UnixTime#2); Animate#2 step quantisation; Precision#1 (MPFR zero
    precision), Median#4 (symbolic Quantile). Declined by design: Complex#1, ND#1, WhenEvent#3,
    SameQ#1, Plus#2, SetAccuracy#1, CharacterRange#2, Import#1, Unprotect#2 (Locked), NDArrayQ#1,
    DistanceTransform#1, FE solvers (DirichletCondition/NeumannValue/NDEigenvalues).
  - Gates: check-linkedlist shows 4 differences that predate Wave 4 (GatherBy, Grad, Integrate
    message, Reverse with a LinkedList level spec) and a stale baseline (195 fixed entries);
    integrate_roach_tests and bronstein_phase5 line 418 failed on v0.6733 before Wave 4 began.
- [x] Wave 5: low findings, nine subsystem groups (2026-11-25/26) -- landed as v0.6743 (core eval;
  89/111), v0.6745 (graphs, linear algebra, ML; 98/114; edge-list graph argument for ~70 heads),
  v0.6746 (special/elementary functions; 87/95), v0.6747 (graphics, geometry; 77/78), v0.6748
  (arithmetic, strings, statistics, random, number theory, dates, Fourier, bitwise; 104/109;
  $MessageList appends no longer bump the clock, a declined Orderless/Flat call rests), v0.6749
  (structural, lists, data structures, packed arrays; 92/99), v0.6750 (image processing; 52 pinned,
  2 partial), v0.6751 (file I/O, control flow, uncategorised; 71/72; General::stop after three
  copies of a message, stdout/stderr registered so stream ids start at 3), v0.6752 (calculus,
  solving, simplification, algebra, series, numerics; 101/118). Another session took v0.6744.
  Integration fixes: duplicate Keys arity row; opform registry union; regex error path (one
  message, at the user's offset); G7 pins re-stated for General::stop; Subsets EXEMPT in
  check-packed-aware; G5's negated-sum and I Pi shift helpers dropped for G1's broader ones,
  inverse-trig tables = G1's evaluated-value cache + G5's Pi/8 entries; Fourier keeps both the
  fpopt and up-front fftl checks. tools/audit_backlog.py now counts pins made through a file-local
  wrapper (31 rows); random-draw rows keep their verdict without a pinned output.
  Report at v0.6752: 2337 fixed / 138 open; critical 14/0, high 212/2, medium 858/61, low 1253/75.
  - Wave 5 leftovers (low): ToString#3 (prefix ! / postfix [[...]] in the printer), Longest#2,
    Interpolation#3/ListInterpolation#3, Trace#4; Log10-style canonical Log[1/n] is done, but
    BetaRegularized#3 (large a, b), ParabolicCylinderD#2 (nu = 10^6); NDArray#5, PageRankCentrality#3
    (per-vertex list), RowReduce#4 (Tolerance); Integrate#5 (ConditionalExpression for symbolic
    endpoints), Maximize#2/Minimize#4, DSolve#1/#3/#4, InterpolatingFunction#1, NDEigenvalues#3,
    NumberFieldIntegralBasis#1, Fourier#3, Exp#3 symbolic part; ImageResize#3 named sizes;
    BeginPackage#1 (Needs), FileNames#2 regex (re-check), OpenAppend#1 FortranForm width (re-check),
    ArcCos#4 / LaplaceTransform#7 partial. Declined by design or as large features: Definition#2,
    PossibleZeroQ#4, Unique#3, Remove#4, FullForm#3/#5, ToString#2, QRDecomposition#2, CycleGraph#2,
    FindShortestPath#2, LinearModelFit#4, MatrixExp#2 (Power), WaveletFilterCoefficients#2,
    BarChart#6, N#1, SetPrecision#1, SetAccuracy#5, SeedRandom#5, ToCharacterCode#2, Gather#2,
    PolynomialLCM#3, PolynomialMod#5, ArrayReshape#2, FactorList#1, PowerExpand#1,
    EuclideanDistance#5, Export#6, Cancel#1, Cos#2, D#3, Sin#5, NIntegrate#4, Normal#2,
    NumberFieldIntegralBasis#2 (needs Cyclotomic).
  - Flaky under load (pass alone): image, dsolve (a 6 s TimeConstrained), pvec (timing ratio),
    parallelmixed*, integrate_elliptic/gr132_1/gammapower, sparse_la_solve, bronstein_nf/perf, nint,
    nminimize, eigensystem, term_editor_latency, repl_pty, meminfo. integrate_roach and
    bronstein_phase5 now pass.
- [x] Wave 6: the last 137 open findings, all severities, five groups (2026-11-26). Landed as:

  | Version | Group | Fixed | Declined |
  |---|---|---|---|
  | v0.6753 | G1: core eval, printing, I/O, time, strings | 24 | 10 |
  | v0.6754 | G2: special functions, numerics, series, statistics | 28 | 12 |
  | v0.6755 | G3: calculus, algebra, linear algebra | 30 | 6 |
  | v0.6756 | G4: lists, graphs, graphics, image, interpolation | 22 | 5 |
  | v0.6757 | G5: MathieuC/S and their derivatives near a_n and at large q | 2 | 0 |

  - **LegendreQ#1**, the last open high finding, is fixed. arb results now come back real when the imaginary part carries no digit.
  - **Integration fixes in v0.6755:**
    - The field generator in NumberFieldIntegralBasis and ToNumberField is now built lazily. G3's build-once change built it on every call and slowed the bronstein_divisors_torsion suite down 30x (12 s to 104 s per statement).
    - The symbolic QR keeps `{{}, {}}` for an inexact zero matrix.
  - **Tooling:**
    - tools/audit_backlog.py has a DECLINED verdict, which holds at any status, carries its reason and is shown in the report.
    - A FIXED verdict with `"doc": true` covers a corrected spec page whose behaviour is pinned (24 rows).
    - Audit children run with MATHILDA_NO_GRAPHICS_WINDOW=1. Animate opened real windows and timed out.
  - **Report at v0.6757:** 2440 fixed, 34 declined, 0 need a verdict, 1 open (of 2475).
    - Declines, each with its reason in review/adjudication.json:
      - **The user's out-of-scope list:** finite-element DirichletCondition/NeumannValue/NDEigenvalues (6 rows), O[x], GIF/TIFF Export, selective Activate, SeedRandom Method, exact wavelet coefficients, Cyclotomic Root.
      - **Design:** no significance arithmetic (SetAccuracy/SetPrecision/Sin#5), no ReadProtected, Locked, PossibleZeroQ not Listable, the `3.0` real form, Remove's identity model, Complex[x, 0.], Cancel/FactorList documented behaviour, BarChart at 10^400, Plus#2's contour form.
      - **Wrong expectation:** Cos#2, SameQ#1 (4.5 ulp), Normal#2.
      - **Need a NumericArray type or Graph presentation options:** FoldList#1, ArrayReshape#2, CycleGraph#2.
      - **Parser-wide changes:** FullForm#1/#3.
    - **Open: CirculantGraph#1.** The answer is right, but a 2*10^7-edge graph costs 33 s and 8.4 GB (about 420 bytes per edge), over the harness's 2 GB cap.
  - **Behaviour changes to know about:**
    - Not and Part print in operator form.
    - A real with exponent -5 prints positionally.
    - Unevaluated is restored on a call that comes to rest.
    - Trace keeps its nesting.
    - Hypergeometric0F1/1F1/2F1 keep their heads.
    - Precision of an MPFR zero is `0.`.
    - `N[x^(1/2)]` is `x^0.5`.
    - Tally and Gather group by SameQ.
    - Some Mathieu signs at q ~ 500 and in the small-q stable band changed to the dominant-coefficient convention.
  - **Flaky under load (pass alone):** repl_pty, integrate_roach (aborted once), dsolve, term_editor_latency, nminimize, image, audit_special_functions.

# Evaluator: aborts that escape their constraint (2026-11-23)

- [x] EVAL-abort-1: an abort escaped every TimeConstrained and aborted a LATER,
  unconstrained computation (min.m: `TimeConstrained[Integrate[f3, x], 30]` then
  `CheckAbort[Integrate[f7, x], ...]` printed ESCAPED after 1.6 s, about 1 run in 2
  under load). Root cause: `src/poly/facpoly_memo.inc`'s memo stack depth
  (`g_memo_stack_top`) was not a TimeConstrained unwind counter. A timeout that
  siglongjmp'd out of a Simplify (here inside ParallelMixedSpecial, under a 0.5 s
  DerivativeDivides candidate budget, through the backstop's allocation safe point)
  skipped `factor_memo_pop`, so that Simplify's memo stayed active for the rest of the
  session and every Factor / Together / Cancel read it. It held entries stored while the
  timeout was in flight: a Together whose inner evaluate() came back Abort[] had stored
  `Abort[] + ...`. A later PolynomialExtendedGCD (InvMod in ParallelMixed.m) got the
  Abort[] coefficients from it, and PolynomialRemainder's expand evaluated the Abort[]
  with no constraint left to own it. Fixed: the depth is registered (facpoly_init) and an
  abandoned memo is freed at the next push; memo stores are skipped while
  `eval_abort_raised()` (factor memo, numeric-call memo, Root numeric cache, DSolve
  autonomous caches, Integrate's fail-memo). Two evaluator paths that kept the sentinel
  as data are closed as well: a head that evaluates to Abort[]/Throw now unwinds the call
  (`Abort[]["E"]` was a stable value; `Catch[Throw[7][x]]` gave `Throw[7][x]`), and an
  aborting Module/With/Block initializer skips the body. Reproduced deterministically
  enough to verify by forcing the backstop at every trip and sweeping the DD budget:
  ~8% escapes before (5 of ~66 runs), 0 of 60 after; 0 of 20 unforced runs. Test:
  tests/test_abort_poison.c. Same class, not fixed (torn state after a jump, no abort
  escape): Simplify's `g_simp_time_budget` / `g_simp_call_deadline` (doubles, not
  restorable by the int-counter registry) are left armed when a jump leaves a Simplify
  that set a TimeConstraint.
- [ ] EVAL-abort-2 (found 2026-11-24, benchmark 261's generator, v0.6714): aborts still
  escape under heavy load. Benchmark 261's `--extend` run (gen_compact.m, every attempt in
  `CheckAbort[... TimeConstrained[Integrate[f, x], 30, $Aborted] ...]`) logged 19-550
  escaped aborts per run (A seeds 107-109 ~98 each, M seed 113 550/1413). All in the
  Integrate step, none from the outer 30 s budget (no outer timeout fired). They start only
  after some prefix (attempt 98-277, timing-dependent), then recur on integrands that
  finish in 0.06 s in a fresh session (`(3 + x^4)^(3/2)`, `1/Sqrt[-1 + x^3]`), so a
  stale pending abort (an inner budget's timer firing after its frame has gone?) is the
  suspect. Replay (Integrate-only, attempts 1-160 of A seed 107, load ~90 on 16 cores):
  tests/data/eval_abort2/replay_A107.m reproduces it from attempt 98; single-integrand prefixes do not, and
  k27 (`1/(x Sqrt[2 + x^4])`) -> {98, 100, 133, 146} escaped once under load and not when
  rerun quiet. Repro needs load (e.g. `yes > /dev/null` x 32) plus the 160-integrand
  replay. Effect so far: skipped generator attempts only (no mislabelled case); the
  shootout reruns a case whose batch line is missing in a fresh process.

# PossibleZeroQ: True for an expression it cannot evaluate (2026-11-24)

- [ ] PZQ-root-1 (found 2026-11-24, benchmark 261's cross-check, v0.6714): with
  `b = Root[(#^2 - Root[#^3 - 2 &, 1]) &, 1]` (a Root over algebraic
  coefficients, which `N` leaves unevaluated), `PossibleZeroQ[x*b - b]` is
  True. A false "zero" is a wrong answer: it certifies a perturbed FriCAS
  antiderivative `F (1 + x/10^6)` of cR-101-423 as correct. Expected: False
  (x b - b = (x - 1) b, b != 0), or at least not True when no sample
  evaluates. Fix in the PZQ sampler: an expression with no numeric sample is
  undecided, never zero; and N[Root] over algebraic coefficients (via the
  resultant norm) would let it sample. Benchmark 261's crosscheck.py guards
  against it (True counts only when D[F, x] - f evaluates at two points) and
  does not translate nested rootOf.

# Kernel fixes for the book-pass findings (started 2026-11-22)

Plan: ~/.claude/plans/mathilda-has-grown-significant-sharded-brooks-of-765472b2-95d0-4752-97b9-a881e445cda8.md
7 worktree workers, one commit per bug, lead integrates serially with +0.0001 bumps and tags.
Dropped: ReadString (matches expected). B9 not a regression (moved to FullSimplify v0.6178).

- [x] W1 core-io: B1 pipe $MessageList, B2 PatternTest printing, B4 kernel package contexts, B5 Dispatch compound keys, B6 linear box infix escapes
- [x] W2 rules-deriv: B3 RHS-condition listing, B15 Derivative[n][builtin], B23 StruveH negative order
- [x] W3 io-bitwise: B7 Export text, B10 BitClear (+ND/compile)
- [x] W4 algebra: B8 inexact GroebnerBasis, B21 Refine chain, B22 Simplify E^x factor
- [x] W5 special-sums: B11 theta real, B12 FunctionExpand spherical/Hankel, B17 Sum 5E, B20 PolyGamma even order
- [x] W6 integration: B18 nonelem gates PMS, B19 log-to-arctanh real, B26 lazy reload, D1 calculus.md stages
- [x] W7 calc-numerics: B13 wavelet NIntegrate, B14 FindRoot exp, B16 Laplace, B24 PV, B25 DSolve step
- [x] Integrate serially (bump, changelog, tag), rebuild, re-verify each repro
- [ ] Book: remove workarounds, mark FIXED in BOOK_UPDATE_REVIEW.md, make pdf

Review (2026-11-22): 23 fixes on main, v0.6666-v0.6688, one tagged commit each, every repro
re-verified on the rebuilt binary; union of 33 touched suites green; check-messages/check-c99 OK;
valgrind identical to the trivial-script baseline (13,440 B definitely lost, 584 errors).
Declined with cause: B9 (deliberately FullSimplify since v0.6178), B18 (time is real
elliptic third-kind work; gating PMS would lose EllipticF answers), B20 (PolyGamma[2,1] stays
by design; FunctionExpand gives -2 Zeta[3]), ReadString (expected).
Left open: InverseLaplaceTransform (deferred by user); machine-path Piecewise breakpoints in
NIntegrate; LaplaceTransform of UnitStep[t-a] (unsigned a) and DiracDelta[t-a]; Export of
an unimplemented named format stays unevaluated; \!\(\^x\) (empty operand) still a syntax
error; Log[E^x] left in some exponential antiderivatives (1/(2+3E^x)).

# Book update pass v0.507 -> v0.6664 (started 2026-11-22)

Plan: ~/.claude/plans/mathilda-has-grown-significant-sharded-brooks-of-765472b2-95d0-4752-97b9-a881e445cda8.md
Backlog/checklist: book/BOOK_UPDATE_REVIEW.md (R1-R19, I1-I27, U1-U19). Docs-only: no version bump.

- [x] P0 triage recorded in book/BOOK_UPDATE_REVIEW.md
- [x] P1 regenerate all transcripts; fix REVIEW R1-R19
- [x] P2 new chapter "Symbolic integration" (Risch tower, Trager, Bronstein, cascade)
- [x] P3 Ch.6 SparseArray + LinkedList sections
- [x] P4 Ch.7 messages/aborts, packages; Ch.10 internals callouts
- [x] P5 Ch.2 REPL rewrite, Ch.1 about
- [x] P6 Part II math chapters (arith, algebra, NT, linalg, special fns full coverage, calculus, numerics, geometry)
- [x] P7 Ch.9 I/O; new chapter "Certified answers" (Lean 4)
- [x] P8 index, make pdf, check-links, ROADMAP, changelog, lessons

Review (2026-11-22): nine parallel chapter agents (disjoint file ownership) + serial integration.
make pdf: 702 pp (was 564), 444 transcripts, no undefined refs/cites, check-links OK.
21 kernel issues found while writing -> BOOK_UPDATE_REVIEW.md "New, found in this pass" (none fixed here).
Open: ~25 new builtins (LinkedList, Push/Pop, MatrixExp, LaplaceTransform, Lean heads, bitwise, ...)
have no site reference page, so the book sets them as \mcode + manual index, not \B links.

# LinkedList everywhere List is supported (started 2026-11-21)

Plan: ~/.claude/plans/i-want-to-thoroughly-keen-frost-of-89e504f6-76f1-49cc-9efb-805f21fb0395.md
Worktree ../Mathilda-llist, branch linkedlist-everywhere (a concurrent session shares the main tree).
Rule: no List/packed/NDArray Expr of a LinkedList argument is ever built (except Normal);
read through spans/peek, write into chunks. Gate: make check-linkedlist (conversion counter = 0).

- [ ] P0 audit gate tools/check_linkedlist_surface.py + Internal`LinkedListConversionCount; substrate (cursor, gather, builder, snapshot); series.c ll_to_list removed
- [x] P1 Map / Select / Listable direct (ll_block private to compiled Normal); ND engines behind NDOperand cores; NumFn
- [ ] Found (List side, not LinkedList): packed and plain Lists disagree for GCD[x], LCM[x] (packed reals answer the reals, plain gives ::exact), EllipticTheta[x, 2] / EllipticThetaPrime (packed inserts a 0 argument), Fourier, InverseFourier, Normalize -- `check-linkedlist` lists them as LISTSIDE
- [x] P2 level walkers (Position/Cases/DeleteCases/FreeQ/Level/Replace*/MapIndexed/Scan/Depth/LeafCount); Apply, Fold*, MapThread, Inner, Outer, Thread, *True, SelectFirst, TakeWhile, Pick, Association
- [x] P3 VectorQ/ArrayQ/MatrixQ/Dimensions/ArrayDepth/Precision; iterators {i, ll}
- [ ] P2 left: the Association family (Counts, GroupBy, AssociationThread, Lookup, ...) moved to P4; LinkedList as a SPEC argument (Delete/Reverse/Array/RotateLeft levels, rule lists) unsupported except Part/Extract/Pick
- [x] P4 sort/sets/tally/gather/split/partition/subsets/rotate/pad/flatten/accumulate/max/min/...
- [x] P5 strings + statistics
- [x] P6 vector numerics, symbolic mappers, Compile lowering
- [x] P7 design doc, data-structures.md, docstrings, changelog; review section

Review (2026-11-22):
- Audit 552 -> 12 findings, 0 CONV (no head converts a LinkedList); the 12 left are deliberate (spec arguments; variable lists of CoefficientRules/Arrays, Minimize family).
- Phases 4-6 ran as three parallel worktree workers. In round 1 all three built all-elements Expr* arrays (ll_view / LLElems / ll_tensor_leaves). The user ruled that out (elements on demand, per slot), so round 2 removed them; the counter now counts any such array.
- Open: Compile[] lowering of the newly supported numeric heads on _LinkedList registers; the List-side defects listed in the changelog.

# Campaign D: every open FriCAS-comparison item (planned 2026-11-21)

Plan: src/internal/bronstein/BRONSTEIN_PLAN.md "Campaign D". Each item closes with the hunts,
ctest -LE nightly -E dsolve, and make bench-integrate-vs-fricas.

- [x] D0 benchmark 260 (generator, corpus, README, make bench-integrate-bottom) (radical at the bottom: elementary-by-construction, non-elementary-by-construction, random)
- [x] D1 support groups (radicals, then kernels, pairwise merges): 45 of the 47 undecided class B decided
- [x] D2 free square root split (E8 over any base, E9 note): 260 81% -> 90% (separation lemma still open)
- [x] D3 theory: E2, E1 notes written and reviewed twice (docs/notes/bronstein_phase5_review.md)
- [x] D3 code: M1a exponential top, M1b primitive top, M1c 256/260 cases (v0.6651)
- [x] D3 M2: the general tower over the curve, weak normaliser, cancellation with a homogeneous solution, least radical exponent (v0.6689)
- [ ] G-pzq-1: PossibleZeroQ false negatives on correct antiderivatives (E^(Sqrt[1 + x^4] + Log[1 + x]^2) shapes; 6 of the 330 M2 stress cases)
  - [x] v0.6702: cut points read at their principal value (every cut function projected onto its cut line once the normal component falls with precision); fixes a wrong True v0.6700 introduced ((Sqrt[Cot] Sqrt[Tan] - 1) UnitStep[-Tan] in exp form) and MPFR ArcTan[-2 I] = +Pi/2 - ...
  - [x] v0.6700: a FALSE needs the top two rungs to agree in value (E3-6 ArcTan residual); a signed-zero imaginary radicand on a cut is re-drawn, read on the exact point (E6d-4)
  - [x] v0.6699: cancellation deeper than the 1000-bit rung (cM-3-152: flat at 2^274 to 1000 bits, a zero at 2000) -- exact-point climb doubles past the ladder; rung-1 plateau no longer against the machine residual; still-falling top rung is a zero. The E^(Sqrt[1 + x^4] + Log[1 + x]^2) stress shapes are still to be rechecked
- [x] Phase R: FriCAS comparison rerun at v0.6688 (4ce8bd355): 256 100%, 259 99%/100% Automatic, 260 99%
- [x] L1 I2 (irrational log coefficients in PLD_0): Lemma E1irr, reviewed, v0.6690
- [x] L2 (v0.6692): the n = 1 witness by the homogeneous RDE_0 (Corollary E1hom, reviewed) -- root0 declines gone at level 1; level >= 2 still declines
- [x] L3 theory: Lemma E2off (one transcendental offset; K(tau0) = K(tau)), reviewed (no FATAL, 4 scope GAPs resolved)
- [ ] L3 code: the staged OL2 list in the note (keep "in Q" vs "in Const(K)" separate; torsion and zero tests symbolic in tau) -- no corpus case needs it
- [x] Return semantics (v0.6695, audit agent + independent check): the evaluator follows the reference; all 35 src/internal sites whose catcher changed are equivalent; NDSolveBVP uses Break[]
- [ ] integrate_roach_tests: one "Subprocess aborted" in a parallel unit-tier run at v0.6698; passes 3/3 alone -- intermittent, investigate (TimeConstrained async?)
- [ ] benchmarks/102-primality-testing: results produced before v0.6695 are suspect (Return inside While in mrRound/strongLucas) -- rerun
- [x] Cascade: Linearity returns Erf/Erfi for elementary integrands -> Risch decision on the whole (one-elem-30, two-elem-45, gauss-elem-10 closed; tanh-elem-38 needs > 4 s of RT); Erf[I z] -> I Erfi[z] (v0.6691). Open: odd-function sign of a negative Plus (Sin[-1 - x], Erf[-1 - x]) for every odd head, as the reference does
- [x] Cascade misses: tan-elem-26, gauss-elem-23 (stage 02 Together probe), tan-elem-32 (closes in 3.6 s idle; DD total CPU budget) -- v0.6691
- [x] 260 two-elem-6: exact-support split, 48 s -> 2.2 s (v0.6693)
- [x] knowles_erf_tests: RoachMeijerG drops the additive constant (v0.6691)
- [x] D4 Erf/Erfi/Ei/li as primitive monomials (C2.3); the 5 prim-rand cases decided (v0.6652)
- [x] D5 (v0.6649): 6 of 7 259 cases; f12-elem-7 closed v0.6652 (exponent lattice HNF)
- [x] D6 slow cases (v0.6699): cM-3-152 7.5 s -> 0.06 s (PZQ + verification in u), two-elem-49 2.9 s -> 0.10 s (powerBasisInverse monomial), cM-4-306 3.3 s -> 2.2 s (exp-kernel budget 0.6 s); cR-1-28 0.1 s (v0.6698)
- [ ] D6: cB-2-1053 is 1.8 s in Trager's own algorithm (Method -> "Trager" column; Automatic closes it at once in QuadraticRadicals) -- a genus-0 shortcut inside Trager must keep Trager's answer form
- [x] D6: cM-4-306's principal-generator step (v0.6700): normalizeAtInfinity through FLINT`PolynomialWeakPopovForm, 1.89 s -> 1.14 s (Trager in u 1.76 s -> 0.73 s); remainder is torsionScreen / divisorIdeal
- [ ] D6 speed: 43 cases over 1 s; evaluator scoping change DONE (v0.6653-57: D + A3 summaries; Trager -14.4%, cM-1-292 -12.8% instructions; docs/design/scoping_substitution.md) -- the algebra-bound remainder is open
- [x] D7 (v0.6650): 10 of the 18 special-function cases
- [ ] D7 rest: 1 left, tani-rand-21 Log[I + Tan[1 + x]] Tan[1 + x] (V = Integrate[Tan] is a log; the remainder needs a dilog ladder in Cos/Tan). Closed v0.6691: tan-rand-5, tanh-rand-32, tan-rand-11, lim-rand-10 (stage 15c ExpRewrite, LogByParts)
- [x] D8 FriCAS report submitted: https://github.com/fricas/fricas/issues/249

# MemoryConstrained (started 2026-11-19)

Plan: ~/.claude/plans/pasted-content-id-30f2-we-should-kind-sphinx.md

- [x] memacct.{c,h}: live-bytes counter, frames, request, builtin
- [x] charge sites: expr.c nodes/strings/ndarray, GMP hooks
- [x] eval poll, tc_deadline_passed, TC unwind
- [x] AbortProtect re-raise; CheckAbort failexpr protected + PropagateAborts
- [x] producers: Range, RandomReal/Integer, ConstantArray, ndbuild_open, ndarray_from_nested_list
- [x] Compile lowering (infer, emit, VM opcodes, disasm, CSE impure)
- [x] registration: sym_names, attr.c, core.c, info.c docstring
- [x] tests/test_memory_constrained.c + abort regression
- [x] docs + changelog + version bump/tag
- [x] verification: build, gates, targeted ctest (32 suites), valgrind, perf (full unit tier not run, at request)
- [x] TimeConstrained cooperative abort (no jump on the common path), shared constraint frames

# Numeric-tower review (started 2026-11-17)

Worktree `../Mathilda-numtower`, branch `numeric-tower-review`. Bug list with ids and
repros: `docs/design/numeric_tower_review.md`. Corpus: `tests/test_numeric_tower_review.c`
(each new fix adds its id's cases there first). Fixed precision is the design: no
significance arithmetic (see memory `feedback_no_significance_arithmetic`).

- [x] Phase 0. Review: 3 mapping passes and about 190 probes; findings A–D
- [x] Phase 1. Crashes and UB: A1 A2 A4 A5 A6, the Times SIGFPE (A3 withdrawn)
- [x] Phase 2. Exact layer: B1–B7
- [x] Phase 3. Machine/MPFR boundary policy: C1 C2 C4 C6 C7 C8 (C5 withdrawn)
- [x] Phase 3 landed: full unit tier green (8 failures triaged: 5 intended expectation changes, a too-broad Complex rule narrowed, 1 load flake); v0.6594 (bff52dd61)
- [x] Phase 4. Remaining wrong answers: v0.6595
  - [x] C3 + E5: `nd_ew_chunk` degenerate flag -> decline -> `ndarray_delist_and_reeval`
        (`ndarray_elementwise(..., &degenerate)`); `real_scalar_value` correctly rounded and
        declines an unrepresentable scalar; reductions wrapped by `nd_guard` (Total, Accumulate,
        Mean, Variance, Std, RMS, moments, MovingAverage, EMA)
  - [x] E11 (new): the plain-list machine fast paths of Mean / Variance / RMS / Moment /
        CentralMoment / Covariance (`stats_machine_ok`) and `Dot` (`dot_decline_degenerate`)
  - [x] E9: `compile_underflow.h`. The IEEE flag (cleared only when set: per-call cost
        stays at parity) or a subnormal result makes a CompiledFunction call / Table element
        fall back. Table checks once per buffer. NIntegrate/Plot/FindMinimum/NDSolve are
        deliberately not covered.
  - [x] D9: `number_followed_by_power` skips the precision mark and `*^`
  - [x] E4: `Quotient` of MPFR operands is `Floor[(m - d)/n]`
  - [x] E2: a machine `0.` times a finite MPFR is the machine `0.`
  - [x] E10 (new, found by the E9 probe): the iterator bound slack is relative (`iter_real_slack`
        in Range / Table / Do / Sum / Product)
  - [x] corpus, spec, design note; gates: c99, messages, packed-aware, array-exactness,
        nd-surfaces; perf at parity (compiled call, packed Table, 10^7 elementwise / Total /
        Mean / Dot)
  - [x] full unit tier green. The one failure, integrate_gr132_1 (4.397.11 hangs), is
        pre-existing from v0.6593 b30890324 (Risch): it reproduces on a v0.6593-only build
- [x] Phase 5. Fixed-precision correctness: v0.6596
  - [x] D3: `expr_log10_abs` on `*_get_d_2exp`; wide rationals; INT64_MIN `-v` removed
  - [x] D4: `value_log10_abs` (a symbolic value by its machine value); digits rounded up
        (accuracy never below the request); `0``a` when no digit is left
  - [x] D8: the precision mark is a strict decimal. ``` 0``-5 ``` withdrawn: not representable
        (a zero's accuracy is its MPFR width)
  - [x] D7: `N::precbd`, `SetPrecision::precbd`; `$MaxExtraPrecision` Infinity / Rational
  - [x] full unit tier green (only the v0.6593 integrate_gr132_1 regression)
- [x] Stress corpus: `tests/test_numeric_tower_stress.c`, 318 exact-truth cases over ten areas,
      generated from `stress_cases.py`. 309 pass; 9 XFAIL = S1-S7 (design note, section S).
      2 cases were wrong and are corrected: the 53-bit `1.*^400` is below 10^400, and
      fixed-precision cancellation.
- [x] Phase 4b. Stress-corpus bugs S1, S3-S7: v0.6598. S2 still needs a decision (complex
      `Equal` tolerance). Also found: the evaluator boundary net (45 sf_* machine fast paths
      returned before their promotion), and wrong `EllipticTheta` q = 0.999 reference data.
- [x] Kahan-style corpus: `tests/test_numeric_kahan.c` (generator `tools/numeric_kahan_cases.py`,
      with an exact-ulp prelude), 307 cases; 300 pass; 7 XFAIL = K1, K2
- [x] Phase 4c. Kahan findings K1 (`a/b` rounded twice via `Times[a, Power[b, -1]]`; x/x was not 1)
      and K2 (complex `Sqrt` via exp(log/2), now `csqrt`): v0.6600. Fixed on every surface
      (scalar, List, packed, NDArray, Compile, complex); corpus 321 cases, 0 XFAIL.
      S2 (complex `Equal` compares parts) accepted as is by the user.
- [x] Phase 6. Policy items, decided by the user 2026-11-17 (v0.6597); landed v0.6604
  - [x] D5 (decided: Underflow): an MPFR result below the exponent range is `Underflow[]` with
        `General::unfl` through `mth_message`, mirroring `Overflow[]`; sign kept (`-Underflow[]`).
        Detect it in `mpfr_binop` and the function paths (zero from nonzero operands, or
        `mpfr_underflow_p`), and add an Underflow arm to `numeric_sanitize_nonfinite`.
  - [x] D6 (decided: keep the default): the MPFR exponent range stays the library default.
        Document `$MaxNumber`/`$MinNumber` as that range. No code change.
  - [x] E1 (decided: demote): a 53-bit MPFR produced by the boundary policy goes back to a machine
        double once its value is in `[DBL_MIN, DBL_MAX]`. Apply it at the same Plus / Times /
        Power choke points (`demote_to_machine_if_fits` / `numeric_lower_mpfr_to_machine`).
        Check: `MachineNumberQ[(1.*^308 * 10.)/1.*^10]` is True.
  - [x] C9a (decided: decimal point): machine reals always print with a decimal point in
        OutputForm/StandardForm (`1.*^15`, not `1e+15`). Rebaseline the affected test
        expectations, checking each with `ToExpression[old] == ToExpression[new]`.
  - [x] C9b (decided: MachinePrecision): `Precision` of a 53-bit MPFR (the machine-precision
        extended-range value) reads `MachinePrecision`, and `Accuracy` follows.
  - [x] D7b, v0.6597 (decided 2026-11-17: SUPPORT both, with docstrings, enforced consistently
        everywhere). Design:
        - Read the LIVE OwnValues at each check through cached `SymbolDef*` pointers.
          A C mirror would go stale under Block / Clear, which restore OwnValues without
          the assignment hook. Cost: a few pointer loads per check.
        - Bounds are in digits: `$MinPrecision` (default 0), `$MaxPrecision` (default
          Infinity). An invalid live value reads as the default.
        - Single enforcement point: every MPFR `Expr` constructor clamps its width to
          [min, max] bits, through a hook that `numeric.c` installs in `expr.c` (layering).
          So literals, arithmetic, functions, N, contagion, Compile's boxed outputs and
          the boundary policy's 53-bit values all obey the bounds. Machine doubles are
          not arbitrary-precision numbers and are unaffected.
        - Requests: `N[x, p]` / `SetPrecision[x, p]` outside the bounds use the bound,
          with `::preclg` (above max) / `::precsm` (below min) through `mth_message`.
        - N's adaptive loop caps its working precision at `$MaxPrecision`, so it does not
          spin through passes the clamp makes identical.
        - Assignment validation in `apply_assignment` (the `$RecursionLimit` pattern):
          min must be a real >= 0, max a positive real or Infinity, and min <= max, else
          `::precset` and roll back.
        - Docstrings for both, the expression-information spec, corpus incl. Block.
- [x] Pre-existing (found 2026-11-17 while triaging the nightly tier; present at v0.6597 too):
  - [x] (issue #137, fixed v0.6619: a locally constant reduced coefficient is abstracted for the u-quadrature) DSolve Chini branch returns a wrong implicit solution for
        `y' == x^2 y^3 - (1/x) y + 1/x` (dsolve_stress t_stress_chini): the back-substituted
        residual is exactly `-1/(6x)`, so `PossibleZeroQ` False is correct.
  - [x] (issue #138, the test was wrong: PossibleZeroQ[O[x]^5] is False in the reference too; the check now tests Normal of the residual) `PossibleZeroQ[SeriesData[x, 0, {}, 5, 5, 1]]` (an empty `O[x]^5` residual) is False,
        which fails dsolve_m5's PowerSeries back-substitution checks (`y'' + y == 0`).
- [x] Phase 9 (user request 2026-11-17, after this campaign): adapt Kahan's PARANOIA
      (C version, people.math.sc.edu/Burkardt/c_src/paranoia/paranoia.html) to Mathilda, in
      three modes: machine floating point, MPFR at several precisions, and mixed
      machine/MPFR (contagion across the boundary). Port its milestones (radix, precision,
      guard digits, rounding, sqrt, under/overflow, Y^X) as a .m program plus a ctest
      driver, reporting PARANOIA's own defect classes (FAILURE / SERIOUS / DEFECT / FLAW).
- [x] Phase 7. Hygiene sweeps: v0.6608
  - [x] F1: audit `mpz_get_d` sites whose result users see; use `numeric_machine_value`
  - [x] F2: audit `mpz_fits_slong_p` sites for LLP64; use `expr_mpz_get_int64` where a
        conservative miss changes an answer
  - [x] E3: `(2/3)^(-2^63)` prints as `(3/2)^(2^63)` (cosmetic)
  - [x] F4: write `tests/test_compile_overflow.c`, or drop the reference in `checked_int.h`
  - [x] F6 (found here): real Binomial Indeterminate at Gamma overflow and integer poles
  - [x] F2 follow-up: Integers Solve `si_verify` `_si` arithmetic to 64-bit, then widen the solver guards;
        classify the ~250 arithmetic `_si`/`_ui` calls with int64 operands; `mpq_set_si` (~24)
        (src/expr_gmp64.c helpers; 157 at-risk sites fixed, 133 classified safe; tests/test_gmp64_llp64.c)
  - [x] Known slow: `N[Binomial[10^8, 1/2], 30]` builds the exact Pi-rational first (as the reference does;
        the quadratic half-integer factorial under it fixed v0.6618: 10^6 96 s -> 0.4 s, 10^7 7.7 s)
- [x] Phase 8. Prevention: a `make check-machine-boundary` gate. Probe every numeric head with
      an NDArray kernel or a Compile lowering at the boundary inputs (+-1.*^308 * 10,
      1.*^-200 * 1.*^-200, 2.^-1074, -0., huge exact scalars) over scalar / List / packed /
      NDArray / Compile, and require agreement. C3, E5 and E9 would each have failed it.
      Ratchet with a checked-in BASELINE, like `check-nd-surfaces`.
  - [x] E12 (first gate finding): a `_Real` Compile argument with no machine representation
        (10^400 -> inf., 1/10^400 -> 0.) declines to the interpreter (`cf_to_double`): v0.6610
  - [x] driver memory cap (a first full run reached 47 GB on Power[3037000500, 3037000500]):
        RSS watchdog per child (MB_MEM_CAP_MB, 2 GB), INT_GROWTH heads skip the int64 edges, -j <= 4
  - [x] triage: harness fixes (Max/Min are not element-wise; Compile machine-typed vs exact
        integer agrees; a timed-out boundary lane voids its list; more INT_GROWTH heads);
        `make check-machine-boundary`; BASELINE of 185 = G1-G10 (design note section G)
  - [x] G1 Compile integer Subtract, G2 packed InverseJacobiDN, G3 machine Mod
        (`mth_mod_machine`): v0.6611
  - [x] G5 subnormal + G6 underflow: default-on lane modes (buffer + Compile): v0.6612
  - [x] G4 (one helper per head: mth_machine_elem.h; Log2/10; Binomial), G7-G9 + Quotient
        decisions, G10 (UB casts, Bessel series caps, pFq cap, HermiteH U form),
        ExpIntegralE escaping: v0.6613. BASELINE empty (assert-empty gate)
  - [x] (resolved v0.6617, design note R) Follow-ups seen, not in scope: HypergeometricU[5.*^9, 0.5, 100.] is Underflow[] though
        ~10^(-10^10) is inside MPFR's range; Underflow[] Underflow[] stays Underflow[]^2
  - [x] Decisions (user, 2026-11-18), all landed v0.6613:
        - G7: IEEE signed zero on EVERY surface (the scalar respects -0.: Arg[-0.] = Pi,
          ArcCot[-0.] = -Pi/2), not -0. read as 0
        - G8: Binomial[2., -1.*^308] is 0. (integer lower index < 0); fix the scalar's arm
        - G9: Log[x, x] is 1. for machine x; the -> 1 rule only for exact/symbolic x
        - Quotient: exact floor of the exact quotient on every surface, so that
          m == n Quotient[m, n] + Mod[m, n]
- [x] Close-out: leaks (`leaks --atExit`: 0 on the three corpora and on 20x every changed path;
      valgrind runs on this macOS but too slowly), USE_FLINT=0 and USE_FLINT=0 USE_MPFR=0 builds
      (both broken, both fixed: v0.6614, v0.6616), `make check-c99`, every gate, merged to main
      continuously (v0.6610-v0.6616), the review section below

## Review: numeric-tower campaign (2026-11-17 - 2026-11-19, v0.6594 - v0.6616)

- **Gates added, all assert-empty:** `make check-machine-boundary` (161 heads x scalar / List /
  packed / NDArray / Compile at the range edges and on ordinary values, ~2 min) and ctest
  `paranoia_tests` (Kahan's PARANOIA, five number modes, 0/0/0/0) and `gmp64_llp64_tests`.
- **Wrong answers fixed after Phase 7:** E12, G1-G10, P1-P5, the D5 Underflow[] arithmetic,
  ExpIntegralE / InverseJacobiDN dropped imaginary parts, machine Mod / Quotient, HermiteH at
  negative order, LLP64 truncation (Thue dropped solutions on Windows), and two USE_MPFR=0
  link breaks.
- **Design kept:** fixed precision; the machine/MPFR boundary policy; IEEE signed zero on every
  surface (user decision); one machine helper per head on every surface.
- **Follow-ups seen, outside the phases** -- all closed v0.6617 (design note section R):
  - [x] HypergeometricU[5.*^9, 0.5, 100.] is Underflow[]: CORRECT (~10^(-4.6*10^10), below
        MPFR's floor 10^(-3.2*10^8); the note misread the range)
  - [x] Overflow[] absorbed symbolic factors and an exact 0: the reference's rules now
  - [x] `N[Gamma[5000000000/3], 20]` was ComplexInfinity: Overflow[] (past the range, not a pole)
  - [x] `HermiteH[-100., 10.]` 0. with USE_MPFR=0: machine Laplace-integral path
  - [x] huge `mpz_pow_ui` exponents: three Power sites aborted the process; guarded (Overflow[] /
        Underflow[]); solveint_exp's enumeration declines powers past 2^26 bits
  - [x] found on the way: `Exp[10.^10]` printed General::ovfl 5x (P3's message, per probe pass)
  - [x] seen on the way, all fixed (design note R7-R10): NumericQ[Overflow[]] / ordering of the
        surrogates and their comparisons (v0.6618); `N[LogGamma[10^6]]` 19 s (issue #139) and
        `N[Binomial[10^6, 1/2], 30]` 96 s (v0.6618); issues #137 (v0.6619) / #138 (test fix)
  - [ ] new, pre-existing (found fixing #137): dsolve_stress `t_stress_linsys_varcoeff`, the system
        `y' == z/x, z' == -y/x` returns a solution in `Log[Sqrt[x^2]]` / `E^Arg[x]` that fails its own
        check; same output at v0.6617

# Bronstein integration campaign (started 2026-11-12)

Living plan: src/internal/bronstein/BRONSTEIN_PLAN.md (phases, design, progress log).

- [x] 0. Bookkeeping (plan copied, this section)
- [x] 1. Spikes and substrate: fieldFn (Trager Field.m), context bridge, Risch`RischDECertified, Risch` builtins on a theta symbol
- [x] 2. Tower.m, Poly.m, Curve.m
- [x] 3. Hermite.m, LimitedIntegrate.m, AlgebraicPart.m (Special.m folded in)
- [x] 4. Puiseux.m, Special.m (exp), Residues.m
- [x] 5. Divisors.m, Specialize.m
- [x] 6. LogPart.m
- [x] 7. Pipeline.m + Method -> "Bronstein" (v0.6518)
- [x] 8. Trager + Bronstein cascade stages (v0.6519; budget profile still to rerun)
- [ ] 9 / 9b. FriCAS stress; integral generator + benchmark 256
- [ ] 10-11. Shape B
- [ ] 13. Close-out

# DSolve PDE corpus + roadmap (started 2026-11-11)

Plan: ~/.claude/plans/let-s-review-all-the-eventual-honey.md. Roadmap: DSOLVE_PDE_PLAN.md.
Corpus: DSolve_test_status/pde/ (Abbasi "PDE in CAS", 2011 records; README.md, STATUS.md).

- [x] Import: raw file + lookup.tsv (2012/2012 rows; Mma 1547, Maple 1802 match the site);
  tools/pde_corpus/import_abbasi_pde.py -> 14 DE_PDE_*.m, 2011 converted, 1 refused (pde-392,
  undefined `bc` in the source)
- [x] Verifier prelude + selftest (16/16, incl. refusing wrong transport/wave/series answers)
- [x] Runner test_dsolve_pde_corpus.c, shared ../corpus_fork.h (ODE runner refactored onto it)
- [x] Classifier tools/pde_corpus/classify_pde_corpus.m -> classes.tsv; report tool with method buckets
- [x] Wrong answers fixed: v0.6497 D[f,{x}]; v0.6498 wave/heat dropped forcing; v0.6499 fos
  Integrate-wrt-expression + PossibleZeroQ value-keyed atoms
- [x] Post-fix baseline (v0.6499): 371/2011 verified (18.4%; Mma 76.9%, Maple 89.6%), FAIL 0;
  14 ctest gates dsolve_pde_corpus_<chap>_tests (nightly; nonpass = measured + max(2, timeouts), FAIL 0)
- [x] valgrind cross-section (valgrind_dsolve_only.m, 50 records, NO TimeConstrained):
  definitely lost 17,464 B (1x) -> 19,096 B (3x), essentially flat; PDE path clean
  (dsolve_parse failure leak fixed v0.6501). Residual per-call growth is in core engines:
  - [ ] ReplaceRepeated: do_replace_all < apply_replace_repeated_nested (~13 KB/pass)
  - [ ] Together: rt_expand_exp_sums < rat_canon_build (~13 KB/pass)
  - [ ] replace_bindings rb_rec < do_replace_all (~12 KB/pass)
  - [ ] zero_test zt_exactify_reals make_rational_mpz (small)
  - note: under TimeConstrained every abort abandons its nodes by design (time-and-date.md);
    the verifier run (valgrind_sample.m) measures mostly that, not method leaks
- [x] v0.6501: TimeConstrained timeout restores Begin/BeginPackage stack + $Context/$ContextPath
- [ ] Waves W0..W9 (DSOLVE_PDE_PLAN.md §2), each to the §3 definition of done
  (plan: ~/.claude/plans/let-s-continue-our-implementat-mossy-hamster-of-*.md, started 2026-12-01)
  - [x] W0.1 n-variable placeholders/verifier (ds_pde_deriv, ds_pde_placeholders,
        ds_pde_multi_indices); the four per-file pde_deriv copies deleted
  - [x] W0.2 shared condition splitter ds_pde_split_conditions (pde_ivp, wave, heat);
        wave checks the user's own f, g; heat's closed form checked against PDE + IC.
        Deviation: the parser still keeps PDE conditions in eq_residuals (moving them
        out would make every neq==1 method silently ignore conditions)
  - [x] W0.3 C[k][a1..am] pinned by arity (pdPinA-style); DSolve`PDECheck builtin
  - [x] W0.4 ds_inert_definite / ds_quadrature (definite inert over K[1]); D Leibniz rule
        for an indexed dummy (closes the K[1] item below); PossibleZeroQ merges inert
        integrals over one range by linearity; pde1 keeps non-elementary quadratures inert
  - [x] W0.5 Method -> "<PDE method>" (dsolve_run_pde_cascade)
  - [x] W0.6 budgets: pde1 / char_n quadratures and the char_n system/Solve under CPU clamps
  - [x] W1 DSolve`PDECharacteristics (dsolve_pde_char_n.c), n >= 3 automatic
  - [x] W1b polynomial first integrals for coupled characteristic systems (v0.6950)
  - [ ] W1c partial integrals: reduce the system by the r < n-1 integrals found, then the
        cascade on the rest; coupled + inhomogeneous (curves from quadratic integrals
        need Sqrt branches: b c (y - z) w_x + ... == x + y + z declines after 5.8 s)
  - [x] W2 two-variable quasilinear (v0.6951): inert quadratures, invariant root choice,
        explicit curves, Lagrange's method for u in P, Q with R != 0 and R nonlinear in u
  - [ ] W2 leftovers: Riccati characteristics (pde-434 solves in ~10 s through the ODE
        cascade -- over the 8 s record budget); pde-566 (characteristic ODE ~5.6 s of its
        6 s budget) and pde-652 (~5 s) are load-sensitive and time out on a busy machine
  - [x] W3 first-order Cauchy problems: DSolve`PDECauchy (dsolve_pde_cauchy.c, v0.6955),
        data on any curve/hypersurface, every branch/root a verified candidate
  - [x] post-W3 (v0.6956-58): Integrate branch-exact Gamma + PMT/PMS gate on symbolic
        transcendental powers; PZQ cancel-only inert merge; FactorList abort guards; ExpSplit
        leaves binding constructs whole (Simplify[Integrate[c ArcTan[x]^n, x]] was c x ArcTan^n);
        characteristics parameter by ratio system, inert/implicit curves, sequential fallback;
        Solve of rational powers of transcendental bases -- 849 -> 1103 verified, FAIL 0
  - [x] O4 (v0.6959): degree-3 polynomial integrals (pde-1411, 1420); W1c reduction by
        polynomial or pair integrals (1377, 1380, 1383, 1414, 1417)
  - [ ] O4 leftovers: pde-1481 (pair integral found, the reduced ODE through ArcCosh does
        not close), 1563; affine constant-coefficient systems (1385-1387, nobody solves);
        reduction with forcing/reaction that need the eliminated curves
  - [x] O5 (v0.6960): nonlinear Cauchy by the envelope of a complete integral, every
        verified solution returned (pde-21)
  - [ ] O5 leftover: pde-78 has two conditions (u(x,0) = u(0,y) = 0)
  - [x] PossibleZeroQ: the confirm phase now applies the false_untrusted downgrade under a
        measure-zero assumption (v0.6961)
  - [ ] PossibleZeroQ (ISSAC paper's run): the screen threshold 2^-12 misses 1e-4..1e-6 errors
        confined to half the plane ~7% of streams; stream-dependent verdicts on corpus keys
        d1030d5e833d8570, 2f71a6ac5c066bdc (false negatives), 4aa0d9f6662d934a (false
        positive: nonzero only on the real segment (-3, -2)); inert integrals differing only
        in the dummy's name are separate atoms
  - [ ] O6 Riccati characteristic ODEs at 5-10 s (pde-434, 530, 556, 566, 606, 652):
        profile a -fno-omit-frame-pointer build; cut the cascade stage that burns the time
  - [ ] scalar ODE gaps from the 6.6-6.9 taxonomy: y' = A e^(ax) + B e^(nu x + lambda y)
        (u = e^(-lambda y) makes it linear; pde-1441, 1789)
  - [ ] pde-70: invariant -E^-u - ArcSin[x/Sqrt[x^2+y^2]] holds only on y > 0 (branch
        region); needs a policy decision on PowerExpand-certified invariants
  - [ ] data on two curves (pde-13/16/32/48): the corpus verifier ignores Assumptions, so a
        quarter-plane Piecewise answer cannot be judged safely -- verifier work first
  - [ ] Integrate quality: Sin[x]^n Cos[x] comes back in an exponential form;
        ArcSin[x]^n/Sqrt[1 - x^2] should close by DerivativeDivides
  - [ ] pre-existing: mathar_indefinite_corpus M10998 NONNUMERIC (baseline 0); local-only
        integrate_symmetry 8 B ledger warm-up (CI passes)
  - [ ] W3 leftovers: two conditions (pde-13, 16, 32, 48: data on both axes); Charpit
        Cauchy (pde-21, 78); an inversion through a cubic's Root (pde-7) declines; general
        solutions still missing for pde-51 (u u_x - u u_y == u^2 + (x+y)^2) and pde-70
        (y u_x - x u_y == E^u, > 8 s)
  - [ ] pre-existing (identical at v0.6948): DSolve`PDEInitialValue on Piecewise wave data
        (pde-388, pde-390) prints $RecursionLimit::reclim before declining; d'Alembert then
        answers.  Find the recursing family probe.
  - [ ] pre-existing: PossibleZeroQ > 30 s on the raw residual of pde-512's answer
        (E^(b x^(1-n)/..) (..) Cos[..] + a x^n (..) Cos[..]), 0.0 s after Together; the PDE
        verifier now tries Together first under a 4 s CPU budget (pde_pzq_true)
  - ODE gaps found by W1 (log, do not special-case in the PDE method):
    - [x] DSolve[{Y'[x] == a Z[x], Z'[x] == b Y[x]}, {Y[x], Z[x]}, x] (symbolic a, b) > 10 s
          -- FIXED v0.6950: Inverse of the eigenvector matrix hung (exact_div_wrapper on b^-1)
          (pde-1370 6.6.1.4 needs it; its first integral b Y^2 - a Z^2 is an
          integrable combination)
- [x] v0.6502: fit rebases indefinite integrals (Duhamel form; no Integrate[., 0]);
  LinearConstantCoefficients no longer declines such IVPs; g_nh_active registered for TC unwind
- [x] **dsolve_tests intermittent SIGALRM in t_m26_general_forcing** -- FIXED v0.6504.
  It was not a stall: `sample` of a hung process showed 93% of samples in eval_dep_forget
  (Module-local reclamation scanning the whole dependency log, O(n^2) under one long
  dispatch frame; the log size depends on earlier tests, hence the heisenbug).  The log
  now chains each symbol's entries, and removal is unconditional, which also closes a
  use-after-free (a mark reset to 0 by a binding bump left dangling entries).
  6 parallel runs: all 400 s alarms before, 152 s pass after.
- Pre-existing ODE gate failures (identical at v0.6496 record by record, so not this session):
  2.2.1 (28, 32, 35), 2.2.16 (1505/1508/1573 UNEVAL, **1582 and 1592 FAIL** -- 1592 is the
  separable IVP y' == 2 x y (1 + y^2), y(0) == 1 returning a 0/0-at-0 branch pair), 2.2.35,
  2.2.52, 2.2.65 (43 non-PASS vs baseline 34).
- Open (found here, out of scope):
  - [x] D[Integrate[g[K[1]], {K[1], 1, x+y}], x] -> malformed List; D of Inactive[Integrate] with K[1] dummy (v0.6949)
  - [ ] FirstCase[e, p, default, levelspec] (4-arg) unimplemented
  - [ ] ODE corpus 2.2.1 red at v0.6496 (2.2.1-28, 2.2.1-32 UNEVAL); Chini stress case
    tests/test_dsolve_stress.c:247 fails at v0.6496 -- both pre-date this session
  - [ ] ODE prelude: implicit answers are "UNK"=PASS unverified; port the PDE implicit-function check

# Gradshteyn & Ryzhik integral review: corpus + triage + GR table (started 2026-11-09)

Plan: ~/.claude/plans/let-s-review-all-integrals-recursive-nygaard.md
Tooling: tools/gr/ (TRANSCRIBE.md contract, check_raw.wls, merge.py, verify_mathilda.py,
build_corpus.py; oracle = tools/mathar/verify.wls + instance.wls).
Buckets: Can-do / Algorithmic (ranked method families) / Table (lazy-loaded GR .m).

- [x] Tooling: transcription contract, syntax checker, merge, Mathilda NIntegrate cross-check, corpus builder
- [ ] Pilot: 2.0-2.12 (p112-120), 3.38 (p395-401), 6.51 (p707-713) -> calibrate yield/accuracy/cost
- [ ] Chapter batches: Ch2 (p112-295) -> Ch3-4 (p296-667) -> Ch5 (p668-679) -> Ch6-7 (p680-907) -> Ch17 (p1156-1189)
- [ ] Spot audit: 2% of pages re-transcribed blind, diff < 1%
- [ ] Mathilda Integrate run (S/N) -> Can-do; WRONG/CRASH/NONNUMERIC bug list fixed
- [ ] NIntegrate DISAGREE list triaged/fixed
- [ ] Triage: docs/design/gr_integrate_triage.md (algorithmic families ranked; table bucket)
- [x] Corpus snapshot committed to tools/gr/corpus/ (5636662df, 2026-11-10; was only in a session scratchpad)
- [x] GR table stage (Method -> "GRTable") -- v0.6493, LAST stage of both cascades, 3745 records.
  STATUS + NEXT STEPS: docs/design/gr_integrate_triage.md (sec. 6). Pending: condaudit re-run with the
  correction step, final corpus pass + tests/ corpora + nightly floors, ch3-7/17 triage, bugs (#132, NSum 6.666,
  Inactive leak, runner Abs check), other-Abs convention review.
  - Design (2026-11-10): engine src/internal/GRTable.m = unification table (x-free subterms -> Optional slots,
    params solved from slot equations, book conds via Refine, numeric self-check); records in
    src/internal/GRTables/{Indefinite,DefHalfLine,DefWholeLine,DefUnit,DefTrig,DefOther}.m from
    tools/gr/build_table.py (verified + S-mode not CORRECT in a baseline run with an EMPTY table).
    C: integrate.c try_grtable after CRCTable (indefinite), try_grtable_definite before Roach-early/NL.
  - [x] engine + generator + C wiring; smoke tests pass (Beta Mellin symbolic+numeric, ArcTan instance)
  - [ ] re-verify NOHEAD records (special functions now exist), finish ch34 pycheck
  - [ ] baseline Integrate runs (empty table) over GR2..GR17 corpora -> run*.jsonl
  - [ ] build table from baseline; second run with table; WRONG/CRASH = 0
  - [ ] triage doc for ch3-7, ctest gr_* nightly, docs, changelog, version bump + tag
- [ ] ctest gr_* corpora (nightly), docs, changelog, version bump + tag
- [ ] AFTER all dev campaigns: G&R integrals as a benchmarks/ gap experiment (user, 2026-11-09)
- Status 2026-11-09: transcription DONE (104 batches, ch2-7 + ch17; gap audit clean -- remaining
  holes are 7th-ed numbering: 3.248.5, 3.851.1-4, 6.290.1-2). ch2 verified: Mathilda 1686/1803,
  Python agrees on 1622 both-verified; 63 both-mismatch (book/reading errors), 40 conflicts blocked.
- Mathilda bugs found by the pipeline (fix phase; minimal repros in scratchpad/gr/bugs.m, bug4.m):
  - [ ] B1 D[Sum[x^k/k,{k,1,n}],x] -> Derivative[1,0][Sum] with leaked index k (D not threaded over Sum, symbolic limit)
  - [ ] B2 TimeConstrained cannot interrupt Sum closed-form/Simplify/FLINT mpoly gcd (G&R 2.673: >25 min past a 300 s budget)
  - [ ] B3 NIntegrate silent WRONG: Int_0^inf J_{7/4}(7x/4) J_{3/4}(7x/4) = 0.630 (true 1/(2b)=0.2857), no message
  - [ ] B4 NIntegrate SEGFAULT: Int_0^inf I_{5/6}(x/5) J_{3/8}(5x/8) K_{5/6}(x/5)
  - [ ] B5 N of infinite Sum of BesselJ stays unevaluated (no NSum fallback in N)
  - [ ] B6 N[Derivative[0,1][BesselJ][3/8,5/8]] unevaluated (order-derivative of Bessel)
  - [ ] B7 Integrate WRONG (ch2 corpus): 2.558.4d -> 0; 2.423.39 Cosh Coth^2; 2.462.3b/10a/10b instances; 2.619.1/2/11 spurious I
  - [ ] B8 Integrate -> Indeterminate on numeric instances of (a+bx+cx^2)^(3/2)/x^3 family (2.263.4, 2.267.6, 2.269.6)
  - [ ] B9 NONNUMERIC closed forms under own Assumptions (2.246c, 2.445.2, 2.451.3a, 2.452.2b, 2.584.92/96)
  - ch2 Integrate baseline (pre-fix, contended CPU): S 1027/1621, N 1314/1621; triage: CAN-DO 1020, INSTANCE-ONLY 289,
    elliptic 192, risch 50, symbolic-order 30, liouvillian 21, BUG 19
  - [x] B1,B3-B8 fixed, merged to main + tagged/pushed v0.6470-v0.6474 (2026-11-09); B2 not reproducible once harness holds values; B9 open (ArcTan/ArcTanh choice ignores Assumptions); divergent Bessel products not detected (run to timeout)
  - [ ] Special-functions campaign RUNNING (worktree agent, from v0.6475): ParabolicCylinderD(109 G&R uses), GegenbauerC(47),
        Jacobi elliptic family(~130), HankelH1/H2 + spherical Bessel(47), EllipticTheta(12), Weierstrass(~15), BetaRegularized,
        BarnesG check, AppellF1/F4 -- all surfaces (machine/MPFR real+complex, ND/packed, Compile), >= reference/scipy speed, valgrind-clean
  - [x] Special fns families 1-7 done on branch worktree-agent-a2a1e3bfda298329b (v0.6475-v0.6481), unmerged; AppellF1-F4 done v0.6485; MPFR compile campaign done v0.6482-84 (151/151 real, 145 complex); full line on branch worktree-agent-a968fb29571eade76 awaiting user merge. TODO: InverseWeierstrassP, BetaRegularized 50-digit speed, Appell F2-F4 continuation, Plot MPFR autocompile
  - [ ] RUNNING (started on top of the 7-family branch, from v0.6482): arbitrary-precision
        lowering campaign -- every special function (existing + new) must lower in Compile[] AND auto-compilation
        at WorkingPrecision > MachinePrecision (real+complex), reusing its arb/MPFR evaluator; add an MPFR mode to
        check-compile-coverage (ratchet). Found: at WP30 NIntegrate falls back to the interpreter for all new heads
        and for Erf, AiryAi, Hypergeometric1F1, EllipticE/K, MathieuC; only Bessel J/Y + elementary lower.
        Machine Compile[] + machine autocompile already work for all new heads (verified with MATHILDA_COMPILE_DIAG=1).
  - [ ] Transcription remaps (main session): MathieuCe/Se -> MathieuC/S[MathieuCharacteristicA/B]; LobachevskyL -> Clausen/PolyLog;
        LommelS1 -> 1F2 form; ThetaN -> EllipticTheta (heads with no builtin: Lommel S/V, Volterra, MacRobert E, Schlaefli stay TABLE/no-head)
  - [ ] Missing heads -> separate special-functions campaign (user): ParabolicCylinderD, HankelH1/H2,
        SphericalBesselJ/Y, GegenbauerC, JacobiSN/CN/DN, AppellF1-F4, BetaRegularized, BarnesG,
        Weierstrass P/Zeta/Sigma, Lommel s/S, theta, Lobachevsky, Volterra nu/mu, MacRobert E

# SIAM 100-Digit Challenge benchmark + holdouts + fixes (started 2026-11-07)

Plan: ~/.claude/plans/pasted-content-id-9fcd-similar-to-fluttering-bentley.md
Register: benchmarks/SIAM100.md. Scorer: benchmarks/siam100_table.py.
Target: on every case, Mathilda's correct digits >= the best of WL / scipy+mpmath /
Maxima / FriCAS, and time < 1.5x the fastest correct system; machine + wp50 tiers.

- [x] Phase 0: harness -- FriCAS column in run_all.py (.input halves, VALUE lines kept),
      siam100_common.{m,py,mac,input}, siam100_cap.lisp, siam100_table.py
- [x] C1 (exp 166) encoded in all five systems, reference by two methods
- [x] Phase 1-2: encode C2-C10, D1-D20 (exps 167-195) with references (weak: C3 40d, D8 5d, D14 12d, D15 8d, D18 7d, D20 7d)
- [x] Baseline run of 166-195, status table in SIAM100.md (benchmarks/siam100_results/baseline_v0.6377.md)
- [x] Phase 3: holdout A written + committed (e1ad3fd0)
- [x] Holdout A pre-fix run DONE: Mathilda 262/600 on target (benchmarks/SIAM100_HOLDOUT_A.md, siam100_results/holdoutA_v0.6377.md) (v0.6377 binary, running; load peaked >30 from holdout-B refs + fix builds -> DIGITS valid, TIMINGS approximate; if speed verdicts matter, re-time from a `git worktree add <dir> v0.6377` build on a quiet machine)
- [x] Phase 4: sealed holdout B, 10 per problem, branch siam100-holdout-b (worktree ../Mathilda-holdoutB, exps 226-255, 6 agents writing; WL verify after scratchpad/WL_FREE), baselines only
- [x] Phase 6 (2026-11-09): final run v0.6460. Originals 69/76, holdout A 506/600, **holdout B 395/600 (single run; now spent)**. Verdict and queue in benchmarks/SIAM100.md; details in benchmarks/SIAM100_HOLDOUT_B_RESULTS_v0.6460.md. Next queue: D17 {0,0} wrong (20), D10 FoldList speed, C6/D8 multi-D NIntegrate timeouts, D14 FEM operator forms, D2 NSum accgl, D18/D19/D20 unevaluated, C3/C5 speed. Any fix needs a holdout C to re-measure.
- [x] Post-verdict trivial fixes v0.6461-67 (pushed 2026-11-09): Element of exact constants, Lookup[a, {Key[k], ...}], GroebnerBasis Method -> "F4"/"Buchberger", Fold/FoldList compiled rows/vectors/exact folds (D10 1684 -> 60 ms), RandomChoice packed array cells, NSum step/digit-length summands (D2 bd2.1/.2/.8/.9 15/50 d)
- [ ] Follow-up queue (non-trivial; holdout B is spent, so these are measured on 166-255 as training data and need a holdout C):
  - [ ] D17: RegionBoundary and RegionDistance absent (252 guarded to "unevaluated")
  - [ ] D14/D18: 3-D and nonlinear FEM (NDSolve/NDEigenvalues on 3-D regions; nonlinear operators)
  - [ ] C6/D8: multi-dimensional NIntegrate timeouts (MPFR cubature; >3-D deterministic rules)
  - [ ] hd10.1: RandomChoice / Log element pipelines slower than numpy (machine kernels)
  - [ ] Packed arrays inside a plain List materialise when ragged/mixed (transparency-gate design; needs a redesign decision)
  - [ ] D2: bd2.7 nested digit sums 0 d; nested cases ending at 0-1 d now ~300-450 ms (original D2 1.6 -> 303 ms) -- honest but slow
  - [ ] C3/C5 speed; D19/D20 remainder (see Phase 5 open lines)
- [x] Phase 5: fix waves (W wrong / X absent / D fewer digits / S slower)
  - [x] v0.6378 NDSolve BVP by shooting (silent wrong answer on two-point conditions)
  - [x] v0.6379 WhenEvent (all integration loops; d12 12d/274ms, d12.wp50 50d, hd12 20/20), v0.6380 NDSolveValue, v0.6381 unlisted unknowns (d13.wp50 50d)
  - [x] v0.6382-86 linalg: MPFR LU honours TimeConstrained; sparse band solver (hc7.2 7.3 s -> 2 ms); exact sparse fill-column wrong answer; MPFR sparse by iterative refinement (hc7 wp50 all 50d, fastest); Norm[m,2] MPFR
  - [x] v0.6387-90 FindRoot vector eqs/MPFR systems/backtracking + get_approx_mpfr bignum Rational (D20/hd20 fixed); minimisers converge to WP (C4 wp50 15->58d); Brent residual test (d13 machine 12d); penalty scaling (D19 no longer returns start)
  - [ ] open: D19/hd19 488 s (FD gradients x 64 vars); D19 wp50 constraints at MPFR; C5/hc5 minimax (Max[] objective); hd4.9 NSum noise; hd3.3-10 unscored; hd15.7 MOL PDE at WP60; C3 Table/N build 1.5 s (speed agent)
  - [x] v0.6391-93 NSum direct summation of fast-decaying series + alternating underflow + EM far-probe hang (c10.wp50 timeout -> 0.33 ms; c8.wp50 2354 -> 1.4 ms), saturated partial sums (hc8.7), Series keeps SeriesData fields exact (hd20.9)
  - [ ] open (NSum agent): MPFR compiler lacks With[] and Sech (hc10.9 wp50 903 ms); hd20.9 wp50 Series 59 s; hd4.4 Moebius-li series ~4d; hc8.7-10 machine 1d short in FindRoot
  - [x] v0.6394-97 FoldList compiled over exact elements (d10 1677 -> 62 ms), packed RandomChoice (hd10 330 -> 13 ms), Partition overhang forms (d18 105 s -> 0.46 s), Table exact-rational kernel (c3 447 -> 70 ms); full unit tier 620/620 at v0.6397
  - [ ] open (speed agent): hc3.10 transcendental Table body 34 ms; d10.wp50 bignum loop 3.7x slower, 2d vs 3d
  - [x] v0.6398-6400 NIntegrate: oscillatory endpoint rule at WP (C1 wp50 0->50d/0.36 s; hc1 wp50 50d), 2-D point singularities (c6 7->11d, hc6 10-12d), MPFR lobes with inexact params (c9 wp50 timeout -> 48d)
  - [x] v0.6401-6407 MangoldtLambda, CubeRoot, RiemannR (+ derivative registry deriv.h, v0.6407), RotationMatrix, ArcLength/RegionMeasure/Annulus, WaveletPhi/Psi; full tier 625/625
  - [ ] open: hc1.7 Cos[Exp[1/x]] (needs u=e^(1/x)); hc6 machine 1-2d short of scipy, hc6.7 3-D; hc6 wp50 MPFR cubature; NIntegrate::accgl prints ~1e-13 for Automatic goals; hd4.7 NSum of Lambda(k)/k^s; d16 NDSolveValue heat PDE (pdeic); NDEigen*/FEM (192,193,219,222,223)
  - [x] v0.6408-11 NIntegrate parametric oscillatory correctness (C9 machine 2->10d), SQP for linear constraints + MPFR linear constraints (D19 488->22.5 s, wp50 50d), cbrt(eps) central step, minimax epigraph (C5 7.6->14d, wp50 50d; hc5 all correct)
  - [ ] open (optimiser): hc9 machine 6-9d (NIntegrate default-goal accuracy); hd19.10 wp50 18d; nonlinear constraints at WP
  - [x] v0.6412-17 NDSolve PDE variable order (d16 pdeic), exact MOL at WP (hd15.7 32d), FEM: NDEigenvalues/NDEigensystem/NDSolve on planar regions (P2, Delaunay, graded), NIntegrate over a mesh, ContourPlot over a region; d14 8d (WL 3), d18 Koch 0.024 off (WL 0.052), d17 5.2d (WL 0)
  - [ ] open (FEM): 10-digit FEM targets need P3+/Richardson; 191 Daubechies data (25-pt default grid vs t~5e-7); hd16 rough data 1-3d (grid from initial data); FEM is machine-only; hd14.6/.10 corner predicate; hd17 crossing nodal lines ~3d
  - [x] wave 2 agents (done): absent heads (RiemannR, MangoldtLambda, CubeRoot, RotationMatrix, ArcLength, Annulus, WaveletPhi/Psi); evaluator speed (Table/N, FoldList, RandomChoice pipelines, D18 polygon build)
  - note: D15 blow-up digits = default PrecisionGoal semantics (not a defect; reference worse); hd15.7 MOL PDE at WP60 returns nothing (open)
  - [ ] wave 1 agents: NDSolve events/NDSolveValue/unknowns/blow-up; NIntegrate WP60 wrong + 2-D digits + MPFR speed; FindRoot systno/non-real + optimiser MPFR stall
- [ ] Post-fix Mathilda run of 166-225 at v0.6411 (scratchpad/s100post, other systems from archived JSONs) -> next fix queue
- [x] Holdout B 25/30 families committed on siam100-holdout-b (3f7fa420), .m halves WL-verified (8 coding fixes; no truth disputed). Note: WL C4 (229) column untrustworthy (NMinimize under TimeConstrained returns box corners after earlier calls); run wolframscript output through a pipe, not `> file` (corrupts)
- [ ] Holdout B C6-C10 (231-235): author still writing; then WL check
- [ ] Holdout B baselines of WL/Py/Maxima/FriCAS (quiet machine), then Mathilda ONCE at the final version
- [x] v0.6418 #129 Linux startup crash (fortified realpath) + check-c99 rule; v0.6419-21 last digits (QK15 constants, tanh-sinh endpoint panel, FindMinimum Armijo); v0.6422 USE_MPFR=0 + LAPACK-less builds; v0.6423-31 speed (packed N, BigInt borrow, Surd index, NIntegrate quiet guard, MPFR Power, compiled WP FindMinimum, flat Plus/Times, quadratic NRoots, machine Series)
- [x] v0.6432 FIXED: NIntegrate numericalized a nested symbolic endpoint (Log[2 + Sqrt[3]]) at machine precision under WorkingPrecision -> 60: NIntegrate[1, {x, -L, L}, WP->60] - 2 N[L,60] = 2.7e-16, result labelled `60 (hd7.8 wp50 31d, pre-existing since v0.6377). Sqrt[2], Log[3] endpoints fine.
- [ ] open: C2 machine 1.7-2.5x (2x2 Det via LAPACK, Select/Tuples); D10 wp50 2.2x (interpreted Fold steps); hd20 machine 1.7-6.6x (exact Table/Series before N); N of an exact array now PACKED (reference: unpacked) -- decide
- [x] Linux CI: Outer vs Table 1-ulp on glibc = interpreter/ND Log used Re clog(x+0I) (glibc: log1p formula) vs VM log -> one helper mth_log_machine_z (v0.6434); basin_hopping seed fragility (918/1000 -> 999/1000, v0.6435); USE_MPFR=0 fm_mpfr_prog_lookup guard (719e5d10)
- [x] x^n surfaces: one double-double machine-power helper for scalar/ND/Compile (v0.6436; 100% correctly rounded; Compile scalar loop +5-30 ns per power on non-FMA x86, packed 2-5x faster); complex overflow -> Overflow[] fallback
- [x] Benchmark fairness: C6/hc6/hd15 .m machine tiers now ask PrecisionGoal 12 (PDE 10) like .py/.mac (5e6147e9); WL+Mathilda must be re-run on 171, 201, 220
- [x] c6.machine PG 12: nested QAGS v0.6433 (19.5 s -> 0.45 s)
- [x] Wave 2026-11-08 (v0.6436-v0.6458): x^n surfaces; KKT refinement for constraints at WP (hd19.10 18 -> 50 d); MPFR compiler With + Sech etc. (hc10.9 OK); Zeta' numeric + NSum MangoldtLambda Dirichlet (hd4.7 1 -> 15/50 d); FindRoot extra Newton step (hc8 +1 d); NIntegrate phase-coordinate endpoint (hc1.7 12/50 d), accgl goal, iterated WP; FEM path integrals, Dirichlet closure, NDEigenvalues Richardson, MOL auto grid + no unresolved answer; Det/Dot small, Table trig kernel (hc3.10 43 -> 2 ms); Together inexact exponents opaque (was silently exact); one numeric inexact Series path (hd20.9 wp50 56 s -> 0.3 s)
- [ ] open after wave: C2 machine ~2x Py (Select over vector tuples: compiled-predicate path is scalar-only); D10 wp50 (bignum loop compiler); hd20.1-8 machine 2-4x Py (exact Series by design); hc6 wp50 timeouts (needs 2-D MPFR method; hc6.1 48 d in 173 s); hd4.4 Moebius-li tail asymptotics; hd19.5/.7 machine 1-2 d (8-digit goals); FEM functionals 7-9 d (P3 elements); hd14.8 9 -> 7 d; hd17 crossing nodal lines; hd16.3/.9 boundary-incompatible data; wp50 MOL rows 25-point grid (explicit MPFR integrator); koch[4] mesher "boundary vertex could not be inserted"; Together[x^2.0 + 1/x] = (1.0 + x^3)/x (reference keeps x^3.) and Cancel[(x^2.0-1)/(x-1)] = 1.0 + x (reference leaves it); hc9 wp50 46-49 d + hc9.8 machine (optimiser agent running)
- [x] Holdout B 30/30 families committed (568b39a1 C6-C10), all .m halves WL-verified, no truth disputes; run_all pipes wolframscript stdout (lost 16/20 lines of 234 to a file)
- [x] Phase 6: final run, holdout B once, verdict (v0.6460; see line above)

Findings so far:
- C1 wp50: NIntegrate[Cos[Log[x]/x]/x, {x,0,1}, WorkingPrecision->60] returns -1.186 (WRONG) in 13.4 s;
  WL gets 9 digits in 0.18 s.
- C2: machine rows 1.8-2.2x slower than numpy (NSolve per bounce); wp50 best (47d).
- C3: dense SVD/Norm 3.1x slower than numpy at n=4096, 12x at n=500; wp50-n100 best.
- C4 wp50: NMinimize[..., WorkingPrecision->60] returns only machine digits (15 vs mpmath 50).
- C5 machine: 7d vs scipy 11d (NMinimize of a minimax); wp50 timeout (all).
- C6 machine: 2-D NIntegrate around corner singularity only ~7d (scipy 12d); wp50 timeout (WL 7d).
- C3 truth only 40 digits (Strebel via Trefethen page); c3.wp50 need 38.
- D16: Mathilda ABSENT WaveletPhi/DaubechiesWavelet (WL has them; others skip).
- D17: Mathilda ABSENT NDEigensystem/NDEigenvalues/ArcLength (WL only).
- D18: Mathilda ABSENT NDEigenvalues, RotationMatrix; ~105 s burned building a symbolic polygon before "unevaluated".
- D19: FindMinimum with constraints + black-box objective makes no progress (WRONG, returns ~start);
  wp50: "general constraints at WP > Machine not supported" (WL 10d, Maxima cobyla 14d machine, scipy 11d).
- D20: FindRoot::nlnum "non-real f during iteration" on an exact-rational real polynomial at wp50 (WRONG/fail; WL/Maxima/FriCAS 50d).
  machine robbins row 14d vs 15d best, 4.5x slower than scipy.
- D18 truth 7 digits (Banjai), D20 truth 7 digits consensus, D16/D17/D19 well defined (D17 exact = 2).
- D12/D13: NDSolve SILENTLY IGNORES WhenEvent (integrates to tmax, no message) -> wrong answers; D13 NDSolve::nrnum.
  NDSolveValue ABSENT. (Highest priority: silent wrong answer.)
- D15: NDSolve PDE ignores WorkingPrecision silently (machine result); machine 3.5x slower than WL (both 3d).
- D14: no FEM (DirichletCondition/NeumannValue ABSENT) -- WL only, 2-3 digits.
- D12 truth 70d, D13 68d, D14 12d consensus, D15 8d consensus.
- C7: wp50 LinearSolve on 20000x20000 SparseArray at 60 digits UNEVALUATED (WL 72 s); n=2000 wp50 97x slower than WL;
  machine 12d vs 16d (but 250x faster than WL).
- C8: NSum-in-FindRoot fine (2x slower than Maxima machine, 24x at wp50); inline NSum with symbolic t inside FindRoot HANGS;
  NDSolve cannot take a PDE (unevaluated).
- C9: NMaximize of NIntegrate: 3d vs WL 7d; wp50 FindMaximum TIMEOUT (WL 26d).
- C10: NSum sech series wp50 TIMEOUT (mpmath 1.7 ms); machine 10x slower than mpmath.
- D1: everyone wrong (digit-indicator NSum).
- D2: everyone wrong (slow series); Mathilda warns accgl but returns 60-digit wrong value.
- D3: machine 11d correct (WL wrong local min) but 29 s; wp50 FindMinimum 197 vars TIMEOUT (600 s).
- D4: RiemannR ABSENT (WL 55d builtin); FindRoot machine returns start point silently (no warning).
- D5: all optimisers stall at the nonsmooth kink (everyone 0d); wp50 Mathilda timeout.
- D6: machine 13d vs 16d (scipy/Maxima); 0.09 ms timing suspicious (warm-up cache?).
- D7: machine 11d vs 15d; wp50 6.5x slower than mpmath; hundreds of spurious Surd::int messages; CubeRoot ABSENT.
- D8: 10-D NIntegrate unevaluated ("Monte-Carlo requires constant finite real bounds"); c2R2 1.65x slower than scipy.
- D9: machine MatrixPower 465x465 3.1x slower than numpy.
- D10: FoldList with pure function over 1e6 elements 14x slower than WL; wp50 bignum loop 5x slower than Python.
- D11: FindRoot rejects vector equation f[th,T]=={4,1} (FindRoot::systno); scalar form diverges (T->58.7) -> nlnum.
- D8 truth 5d consensus (MC); D9 exact rational; D10 64d consensus; D7/D11 70d+.
Holdout A findings (dev set):
- hd20.9: Series of an inexact expression numericalises SeriesData fields (point/orders become 0.0, 5.0) -> Normal fails -> WRONG.
- hd20.1-9 wp50: FindRoot WorkingPrecision->60 "non-real f" (same as d20) -- unevaluated.
- hd19: FindMinimum + LinearSolve black box with box+volume constraints wrong on 9/10 machine rows; WP>machine equality constraints unsupported.
- hd16-18: NDSolveValue(PDE)/NDEigenvalues/NDEigensystem/Annulus/ArcLength ABSENT (WL only, 0-5 digits).
- LinearSolve badly scaled triangular: spurious "no solution"/badly conditioned warnings, 6-10 digits lost.
- hd6: wp50 NIntegrate 2.5-10x slower than mpmath; machine typically 14 vs 15 digits.
- hd7: FindRoot WP60 returns complex roots with tiny Im -> Surd::preal noise; machine 11d vs 13-15; hd7.8 wp50 31d.
- hd8: 3-D machine NIntegrate timeout (WL 8d).
- hd9: machine MatrixPower 3-5x slower than numpy.
- hd10: FoldList pure-function loop 7-12x slower than WL; Exp[Mean[Log[RandomChoice[..,10^6]]]] 47x slower.
- hc1 (196): wp50 NIntegrate WRONG on hc1.5/.9/.10 (0d, 18-55 s; WL 9/40/3); hc1.6/.8 2/6d vs WL 8-12/13-44; hc1.1-4 best.
- hc2 (197): all correct, fastest at wp50; machine 1.6-6.1x slower than numpy (per-bounce NSolve overhead).
- hc3 (198): all digits, fastest at wp50; machine Norm/SVD 5-12.5x slower than numpy (all 10 rows).
- hc4 (199): machine correct & fastest on all 10; wp50 NMinimize never refines past ~16 digits (mpmath polish 50).
- hc5 (200): NMinimize of discrete minimax only 6-8d machine (WL 13-15, scipy 11-12); wp50 timeouts.
- TOOLING: wolframscript whole-file runs of 199/200 drop CHECK lines intermittently (license contention?) -- watch in run_all.
- hd1 (206): all systems fail (digit-pattern sums); Mathilda wp50 timeouts; IntegerString[n,3] summand unevaluated in NSum.
- hd2 (207): nobody reaches 10d; Mathilda mostly matches/beats others.
- hd3 (208): machine global min found on all 10 (11-12d, others 15); FindMinimum WP60 returns only ~12d (WL 50 on 3).
- hd4 (209): RiemannR ABSENT, MangoldtLambda ABSENT; FindRoot "non-real f" again (hd4.9 machine); NSum Gram series wp50 timeout.
- hd5 (210): Norm[A, 2] UNEVALUATED on arbitrary-precision matrices (blocks every wp50 row); Frobenius-norm FindMinimum 0d (others 10-13).
- The earlier baseline kill (exit 144) was an agent's pkill -f "Mathilda -file"; baseline was resumed for 191-195, data complete.
- hd11-15 (216-220): WhenEvent ABSENT (all hd12 fail); NDSolveValue ABSENT;
  ** NDSolve two-point BVP {-u''==Exp[2x], u[0]==0, u'[1]==0} returns u(1)=-6.6e-23 SILENTLY (true 2.097) ** -- top-priority silent wrong answer;
  Bratu BVP NDSolve::underdet; NDSolve[sys, x, ...] with more unknowns than listed -> nrnum (WL accepts);
  FindRoot[f[th,T]=={a,b}, {{th,..},{T,..}}] opaque NumericQ fn -> systno (all hd11);
  blow-up endpoint 8d machine (scipy 13), WP60 only 32-33d; hd13 machine/wp excellent & fastest.
- hc6-10 (201-205):
  ** WP60 sparse LinearSolve (parallel MPFR LU) IGNORES TimeConstrained (>12 min twice in full-file runs; 60 s alone) ** -- abort-check gap in the parallel LU;
  hc6 machine 2-D NIntegrate 7-9d vs Py/Maxima 11-13; wp50 all timeout (nobody correct);
  hc7 machine sparse solve 13-4100x slower (hc7.2 5.4 s vs 1.3 ms pentadiagonal!), wp50 unevaluated (hc7.1) / timeout (5) / ~100x slower (4);
  hc8 NSum over BesselJZero non-convergent (hc8.7); wp50 NSum eigen-series 73-297x slower than mpmath; machine 2.7-13.5x slower;
  hc9 FindMaximum WP60 stalls at 32-39d (mpmath findroot 50); NMaximize∘NIntegrate wp50 timeouts;
  hc10 2-D NSum wp50 no answer (hc10.3/.8); hc10.6 wp50 212x slower than Maxima.
  Tooling: wolframscript drops later lines after NMaximize overruns TimeConstrained in a file (abort escapes vrun?) -- WL C9 column under-reports;
  201/202 halves edited after full-file run -> re-run in the holdout-A pass.

# ISSAC '97 Systems Challenge benchmark + fixes (from 2026-11-06, v0.6225)

Plan: ~/.claude/plans/let-s-review-the-mathematica-hazy-bumblebee.md
Benchmark: benchmarks/126-135 (issac97), register + status in benchmarks/ISSAC97.md (the source of truth; update its status column per fix).
- [x] Step 1: experiments 126-135, run_all bench-timeout + group H, first run both columns
- [~] Tier 1 wrong answers: W5 NSum (v0.6226); W1-W4 NIntegrate, W6 LinearSolve (agents)
- [~] Tier 2 options/args: A1-A9 (agents: FindRoot, NDSolve/FindMinimum, linalg)
- [ ] Tier 3 absences: X1 PolyLog Integrate, X2 Limit (agent), X3 LUBackSubstitution (agent), X4 GaussianQuadratureWeights, X5 FunctionInterpolation
- [~] Holdout: experiments 136-145, 100 problems (agent); every fix re-checked against its family
- [~] W17 TOP PRIORITY (user): PossibleZeroQ[Pi/3^700] / Pi/3^700 == 0 True -- zero test magnitudes in doubles; fix + audit every double-magnitude site (agent)
- [~] GROEBNER (user, 2026-11-06: "we absolutely need highly efficient Groebner bases"): state-of-the-art exact engine over Q -- F4 mod p (GBLA-style elimination), multi-modular CRT + rational reconstruction with a verified lift, DRL -> FGLM/sparse FGLM for zero-dim lex; standard families katsura/cyclic/noon/eco/reimer + dense random, DRL and lex, timed vs baseline in benchmarks/122 (agent)
- [ ] TARGET (user, 2026-11-06): all 240 holdout-A cases CORRECT and FASTER in Mathilda than the baseline (not just within 1.5x): wave 2 = wrong/incomplete, wave 3 = every SLOWER case by area
- [~] Holdout B (sealed, agent authoring; branch kept off main until the final run): once the holdout-A fixes land, a fresh 100-problem holdout written by an agent that sees neither the fixes nor holdout A; run on final main only, never fixed against in this campaign (holdout A became training data once its failures were fixed)
- [ ] Before final holdout-A scoring: re-run the baseline column for 142 and 145 (their h7 N rows and h10.7 changed after the baseline was taken)
- [x] Before push: nightly-tier check (2026-11-07: no campaign regression; Eigensystem nonsymmetric eigenvectors (pre-existing, exposed at v0.6252) fixed v0.6340; bench_pack/bench_eval rescaled to the faster calibration; dsolve stress, solve_corpus, dsolve_corpus failures identical at v0.6225) -- -- dsolve_stress / dsolve_m5_stress / dsolve_m12_stress stop at their first assertion on main (v0.6316); compare with a v0.6225 build of the same targets; fix any regression from this campaign
- [x] PUSHED 2026-11-07: main 8edb9c4d..2c780d44 and tags v0.6226-v0.6342 to origin
- [x] Wave 4 (user, 2026-11-07) done v0.6343-v0.6373; holdout C (sealed) at v0.6373: Mathilda 228/249 vs baseline 231/249, faster in 185 of 215 both-correct; open cases in benchmarks/ISSAC97.md --: holdout B gaps (B becomes training data) + sealed holdout C to re-measure overfitting
- [x] FINAL: user asked to push commits + tags once everything lands (git fetch --tags; check no remote tag collides; git push origin main --follow-tags)
- [~] Tier 4 bottlenecks: B1-B3 Series/Residue (agent), B4-B5 MPFR linalg (agent), B6 RootCount, B7 NSolve deg 1000, B8 inexact GB, B9, B10

# Roach algorithms: Integrate[..., Method -> "Roach"] (from 2026-11-05, v0.6189)

Plan: ~/.claude/plans/pasted-content-id-62fd-solving-integral-lexical-sparrow.md
Papers: Roach ISSAC'96 "Hypergeometric Function Representations", ISSAC'97 "Meijer G Function Representations", Quantum 2008 (all in ~/Documents/Research/post_phd_research/algebraic_integration/research_papers_and_books/).
Baseline v0.6189: paper integrals 7/30 correct, 2 WRONG (#25, #26); pFq values 2/11; '96 gallery 0/13; '97 gallery 0/13 closed.

- [x] Phase 0 (v0.6197): WRONG #25/#26 from LinearRadicals (get_degree_poly on unexpanded radicand); #3 abort = Limit`Scoped re-scoping recursion. Fixed + tests; ctest 600/602 (meminfo, parallelmixedtower: load flakes, pass alone)
- [x] Phase 1 (v0.6203): pFq engine (src/special_functions/hrep_*.c, companion-basis module, FLINT), seed certs, Deriv formula, FunctionExpand hook
- [x] Phase 2: done on branch feat-struvel-anger-kelvin 7241091b (agent); merge pending
- [~] Phase 3 (v0.6203): Lerch Phi + roots of unity, integral-formula generated certs, Euler/Pfaff/Kummer, unit theorems + limit, 2-param families. OPEN: PFD duplication, Struve L/Kelvin certs (after Phase 2 merge), 2F1(1,1;2/3;8/9) prints with (-1)^(1/3)
- [x] Phase 4 (v0.6203, v0.6205): Slater -> pFq engine; G-module walk incl. log case; Struve L certs + order reduction
- [x] Phase 5 (v0.6206-07): Method->"Roach" in src/internal/RoachIntegrate.m (PBM table, one/two-G, full 2.24.1 conditions, Log^k by d/ds, Lerch term, E^-x / Tan substitutions, IBP, numeric check). OPEN: Cauchy PV theorem (#20), G^{4,3}_{4,4} at 1 (#18), #9, #24; public MeijerGReduce builtin not exposed
- [x] Phase 6 (v0.6211): Integrate`Elliptic (agent), all 7 Roach elliptic integrals
- [~] Phase 7 (v0.6209, v0.6211): Roach + elliptic as late fallbacks in the Automatic cascade; corpora unchanged vs main (main has pre-existing WRONG: M6869/M6895/M8659/M8723, extreme 31/32 -- agent fixing). Default Integrate: 25/30 Roach integrals (7 before). OPEN: benchmark, RoachCorpus.m

# FeynCalc round 14: last failures + speed (from 2026-11-04, v0.6166)

Status v0.6176: per-dir 13391/13412, 2 SKIP as UNSUPPORTED (parallel subkernels; user decision), 19 left. Fixed this round: Replace whole-expression (v0.6174), #126 quotient follow-up (v0.6175), numloop seed + Collect head (v0.6176: TID-ID50, Solve3-ID2).
Remaining, by cause (bisect reports 2026-11-04; repros in scratchpad agentG7/, agentS2/, agentX/):
- A Simplify[e, sum == 1] per-subterm reduction (simp_builtins.c simp_reduce_by_equations): Prepare ID11/13/14
- B nested Collect + Factor-oriented coefficients (try_collect_per_variable; simp_split_additive n<4 gate + raw-symbol linking): Parametrize ID6/20/11, FourDivergence-ID18, PauliTrickAnticommutator-ID3 (3 u.v - D u.v -> -((-3+D) u.v)), DiracTrace-ID71 (component split, first-term rule)
- E fold monomial into power of same product (simp_power.c): Parametrize ID9
- H common base with integer-differing exponents, shared Together/Simplify helper: Parametrize ID44, ID10 (with N)
- N D[f, {x, n>=2}] keeps x-free factors outside (deriv.c higher_order_partial): Parametrize ID10
- Q quotient orientation: expanded denominator leading positive, sign into numerator sum or outside (FCDiffEqChangeVariables ID1-3)
- P partial monomial content from Collect[_, m] (AddScalingParameter-ID6): only full gcd
- M match_flat_leftover element-driven subset order (match.c ~3139): DiracOrder-ID54
- R cubic/radical conventions (solvepoly.c solve_cubic_radical; power.c bigint square part, trial bound ~65521; rationalised quadratic root): SharedToolsFRH-ID2, Factor3-ID14

Agent findings to act on (repros in scratchpad agentW/agentT/agentP):
- Matcher (W, M): Orderless/Flat first-match order differs -- reference assigns elements to slots first, bare blanks take leftovers, nested Orderless arg orders tried before moving elements; rest_. (Optional) is enumerated first because the reorder is skipped when any_opt (match.c ~1882-1940, ~2190-2520). Repros: pc[L[i4],L[i5]] hd[1,L[i5]] hd[3,L[i4]] UpValue; ReplaceList[ch[e,j] ch[x,i] Aa[i,j], r_ ch[a_,ii_] Aa[ii_,jj_] :> ii] = {j,i} ref; Replace[s[1] s[2] s[3] s[4], rest_. s[a_] :> {rest,a}] = {s[2]s[3]s[4],1} ref. Fixes TID-ID65 (WRONG answer: drops D*SPLRD via LCPC PairContract), DiracOrder-ID54, PauliChainJoin-ID19, SUNSimplify-ID83/84. Also Replace at level 0 matches a subset of a Flat head (Replace[a+b+c, a+b -> x] gives c + x; ref unchanged) -- wrong.
- T: (1) Factor's sign-rearrangement veto on product ties (simp_search.c ~782) -- reference takes lower LeafCount on SC tie for products; (2) per-coefficient factoring after Collect (try_collect_per_variable); (3) simp_pipeline_rational ties take Together's form; (4) simp_split_multiplicative lifts 1/96 + Apart (SUNSimplify-ID23).
- S: FourDivergence-ID18 Simplify collect over Sqrt[m^2 - sp[q,q]] + sign out of coefficient; Cardano form (positive radicands, real root first) for Solve/ToRadicals (SharedToolsFRH-ID2, Factor3-ID14); Sqrt[27067195991679469617841] = 104729 Sqrt[2467796558401] (square part beyond trial division); TID-ID50 0 -> 0. inside FDS (ExplicitLorentzIndex[0.]); FCLoopFromGLI-ID29#2 + FCLoopFindIntegralMappings-ID14 need $ParallelizeFeynCalc / LaunchKernels.
- Follow-ups: SeriesCoefficient[FresnelS[x], {x,0,n}] returns unflattened Times; Block[{Times}] reference still folds numbers; FortranForm narrow-width break choice; Unique[{"a","b"}] counter per element.

Plan: ~/.claude/plans/let-s-continue-our-feyncalc-wondrous-castle.md
Reference run saved (local) in packages/feyncalc/harness/ref_wl/.

- [x] P0 per-dir run at v0.6166: 13371/13412, no losses vs BASELINE_PASS (+Factor3-ID10, SharedObjectsBehavior-ID201); geomean 1.42x (1.51x at r13b; uniform ~10% drift, the same binary varies ~10% run to run -- interleave A/B for speed claims)
- [ ] W  (NEXT) DiracTrace-ID46 done v0.6168 (Factor sign on expansion); ID70 is equal (dummy labels), TID-ID65 (WRONG answer), DiracOrder-ID54, PauliChainJoin-ID19, SUNSimplify ID83/84: matcher Orderless/Optional binding order (src/match.c)
- [ ] G7 FCFeynmanParametrize ID6/9/10/11/20/44, FCFeynmanPrepare ID11/13/14 (causes A, B, E, H)
- [ ] T  form ties (agentT report 2026-11-04: four Simplify mechanisms, not one tie rule -- see review below): DiracTrace-ID71, FCDiffEqChangeVariables ID1-3, PauliTrickAnticommutator ID1/3, SUNSimplify-ID23, AddScalingParameter-ID6
- [ ] M  SUNSimplify ID83/84 (Flat+Orderless rest_ binding order)
- [x] P  FCToTeXPreviewTermOrder ID1-4: InputForm nested-paren printer v0.6169 + Block clears attributes/builtins v0.6170
- [x] F  Write2 ID1-3, 5-7: FortranForm/CForm printer + OpenWrite/ToString FormatType+PageWidth + MantissaExponent exact exponent ; v0.6167 (+6). Follow-up: reference line-break choice at narrow widths is global (breaks before a parenthesised factor), ours greedy
- [ ] S  singletons: FourDivergence-ID18, Solve3-ID2, SharedToolsFRH-ID2, Factor3-ID14, TID-ID50 (MSG), FCLoopFromGLI-ID29#2, FCLoopFindIntegralMappings-ID14 (LaunchKernels)
- [ ] SP speed: profile done (agentSP, scratchpad agentSP/agg_*.txt): interpreter overhead dominates (eval 25%, malloc 15%, matcher 12%, node new/free 10%, rb_rec 5%, Set value walks 4%, canonical order 5%). Done: lazy has_return v0.6171. Next, ranked:
  1. rb_rec/replace_bindings substitution skeleton per rule (match.c ~2640) + ov_inject_rec (options_builtin.c ~411): 5-8% corpus
  2. eval_mentions_symbols_of on every Set (eval.c ~3630): needs a per-node symbol summary
  3. allocation: expr_new_function two mallocs (node + args), real_value_cmp mpz inits: 8-12%
  4. sort.c symbol_cmp strrchr per compare -> cache short-name key; rational fast path
  5. Isolate: stored values re-evaluated when extracted via DownValues (0.5x file)
  6. apply_up_values per-arg def lookups -> per-outer-head bit; evaluator arg-classification bitmask
  7. Collect2-ID11 bulk Expand of a 100k-term sum (expand_range_first)

# MathieuS[a, q, z] + MathieuSPrime (v0.6166, 2026-11-04)

Plan: /Users/user/.claude/plans/pasted-content-id-0290-following-on-golden-cookie.md

- [x] 1. Machine kernel: odd flag, sine sums, parity at integer nu, imag_kind_s, Taylor arm at small |z|
- [x] 2. Arb kernel: odd flag, Clenshaw/Horner sine forms, imaginary-axis parity fix (MathieuCPrime bug)
- [x] 3. Bridge, builtins, exact/parity rules, sym_names, docstrings, D/Series, ND kernels, AWARE, Compile
- [x] 4. tests/test_mathieu.c: 10 MathieuS groups + MathieuC regressions
- [x] 5. Benchmark rows + numeric_sweep probe; docs, changelog, version

### Review
- The reference shares MathieuC's coefficients for S: C + I S is Floquet (checked to 30 digits).
  It is WRONG for complex a (ODE residual about 3) and at a = a_n (residual -4.5), where we return 0.
- Found and fixed in the shared plan:
  - b_{2j} gluing divided by the zero centre coefficient; replaced by fold-based glue_integer;
  - inverse iteration was singular at the snapped nu;
  - Newton's noise floor near band edges;
  - nu tie for a < 0, which flips the sign of S;
  - truncated complex-z sums at the window edge;
  - CPrime zeroed on the imaginary axis.
- Speed:
  - 10^4 digits: 0.15 s wall / 0.24 s CPU (reference 0.27 s), from two worker threads plus a top-down Newton schedule;
  - 500 digits: 1.2 ms (reference 5.7 ms);
  - se_2 over 10^6: 20 ms (scipy 765 ms);
  - generic S over 10^6: 19 ms (reference about 126 s).
- Gates:
  - c99, messages, packed-aware and compile-coverage pass;
  - ctest -LE nightly passes 589/589;
  - valgrind definitely-lost equals the startup baseline (13,440 B) for 1x and 6x workloads.

# MathieuC[a, q, z] + MathieuCPrime (from v0.6164, 2026-11-04)

Plan: /Users/user/.claude/plans/pasted-content-id-c7dd-in-src-special-f-velvet-hinton.md
Normalization (verified vs reference): generic nu -> sum c_k cos((nu+2k)z), sum c_k^2 = 1;
integer nu -> DLMF (int ce^2 = pi).

- [x] 1. Reference grid (signs, branches, near-characteristic, exact cases)
- [x] 2. Machine helpers + (a,q) coefficient cache
- [x] 3. arb kernel in flint_num_bridge (precision ladder; 500 / 10^4 digits)
- [x] 4. mathieu.c builtins, exact/parity rules, attrs, docstrings, sym_names
- [x] 5. ND kernels, AWARE, Compile, D, Series
- [x] 6. tests/test_mathieu.c + valgrind
- [x] 7. Benchmark rows (vs wolframscript, scipy)
- [x] 8. Docs, changelog, version bump, commit + tag

### Review
- Normalization: matches the reference wherever nu is real. For complex nu, the user
  chose the analytic Sum c_k^2 = 1, which leaves a z-constant factor against the
  reference (ratio-constancy tests).
- Speed:
  - 500 digits: 1.5 ms (reference 16 ms); 10^4 digits: 0.40 s (reference 0.70 s).
  - 10^6 machine points: 15 ms. ce_2 over 10^6: 17 ms, against scipy 920 ms.
- Wrong reference value: at MathieuC[-1, 2, 5 I] the reference returns ~1e45; mpmath confirms ~1e-3.
- Gates: c99, messages, packed-aware, compile-coverage, nd-surfaces and array-exactness all
  pass. Valgrind of the REPL session equals the startup baseline.
- Also fixed: the Attributes print order (NHold* before NumericFunction).

# Issue #125: DifferentialForms package (from v0.6162, 2026-11-04)

Reporter: `<< DifferentialForms.m; d[x]` gave `Dt[x]`. Plan: corpus of every exported
function + usage examples + identities, compared with recorded answers, root-cause kernel fixes.

- [x] H1 harness: tools/check_differentialforms.py + tools/differentialforms/run_df_cases.m + tests/differentialforms/corpus.m (236 cases), `make check-differentialforms`; package local in packages/differentialforms/ (untracked)
- [x] F1 Literal = HoldPattern for matching (SYM_IS_HOLDPATTERN) -- the reported bug
- [x] F2 positional ReplacePart[expr, new, pos(, npos)] (Indices -> Basis/HodgeStar/...)
- [x] F3 named operator heads interned System` (\[Wedge] reached package's Wedge rules)
- [x] F4 Dt honours Constant (wrong answer: ball Stokes 4/3 Pi R^3 == 2 Pi^2 R); Attributes[{...}]
- [x] F5 Context["name"] via $ContextPath
- [x] F6 display: SequenceForm, Format[..., InputForm|TeXForm], HoldForm kept in InputForm, held 1*x, TeX strings
- [x] F7 tests/test_package_compat.c; docs; changelog; v0.6163
- [ ] Follow-up: notebook LaTeX channel (print_latex.c) ignores FormatValues -- the notebook shows altform[1, {x}] while the text payload shows (1) dx
- [ ] Follow-up: draft #125 reply (show user before posting)

## Review (v0.6163)
- Corpus 236/236 (recorded answers cached locally; 44 identities all True; 10 TensorProduct cases are hand-derived `expect`).
- Harness trap found: a Do loop variable named `c` in the driver captured the corpus's free symbol `c` (Do binds dynamically) -- driver locals are $-prefixed.
- Valgrind: definitely-lost identical (13,440 B / 420 blocks) for Print[1], 1x and 20x of the new paths.

# DSolve corpus verifier: PossibleZeroQ only (from v0.6160, 2026-11-03)

The prelude's dsResidVerdict accepted a branch when a majority of six real sample
points were small -- a numeric acceptance path (forbidden: PZQ is the verifier).
1582's explicit branches satisfy the ODE only on Re(x/(1-Cx)) > 0; PZQ says False.

- [x] V1 prelude: dsResidVerdict = TimeConstrained PossibleZeroQ on the symbolic residual (True OK / False BAD / undecided UNK); UNFIT only for IVPs
- [x] V2 re-run all 66 corpora, old vs new verifier, diff per-record verdicts
- [x] V3 triage each new FAIL: branch-restricted answer (DSolve bug) vs PZQ false negative (PZQ bug)
- [ ] V4 fix the separable inversion (1582 class) -- keep only branches PZQ verifies, else the implicit relation
- [ ] V5 further fixes by class; re-gate; STATUS/README/PLAN/changelog; bump + tag

## Review (v0.6161)
- Verifier: PZQ, then PZQ∘PowerExpand (raw, then radicands factored) per the user's branch policy; IC at a removable singularity by two-sided Limit; UNFIT only for IVPs; harness loads distributions.m (was missing: DiracDelta[-1] unevaluated).
- PZQ fixes: ladder resolve on exact point + top-two-rung trend + unresolvable point -> re-draw (1585); distribution stage zero_test_distrib.c (1506 class); trigexp FALSE untrusted with opaque generators (1118).
- Corpus: non-PASS 996 -> 1008 (27 P->F, 14 P->U, 3 U->F, 29 U->P). 7 gates raised to measured.
- Open (V4/V5 work queue): Re/Im of symbolic roots (1292/3571/5808); Arg in Integrate system answers (1439/2707/2761/2778/4550/4575); radical inversions (1582, 5016/5017/5047/5048, 5335/5343, 1592, 3056); 14 IVPs with unfitted C at a singular IC point; Limit[Sqrt[x^2]/x, x->0, Direction->1] = 1 (wrong).

# Nasser's 2026-11-03 report (7 DSolve items), from v0.6158

Plan: ~/.claude/plans/let-s-fix-the-following-sprightly-scott.md

- [x] W1 dsolve_parse flattens nested equation/condition lists (items 1-3, item 4 IVP)
- [x] W2 Integrate`QuadraticRadicals symbolic a: opaque Sqrt[a] in Euler I (dropped Log = wrong answer), expanded-radicand degree (110 s), closed form + Collect tidy instead of the Euler decline
- [x] W3 SymmetricSquare: expand exponents, distribute mu (x^a C1 + C2 + C3 x^-a)
- [x] W4 LowerDerivativeReduction: all branches, ds_sqrt_extract_squares (shared), Cauchy repeated integration, inert fallback (items 5, 6)
- [x] W5 separable inversion Solve muted (Solve::nongen)
- [x] W6 ds_tidy_integrand on held integrands (item 7)
- [x] tests (test_dsolve 4 new, test_integrate_quadrad 1 new), docs, changelog
- [x] corpus gates (66) vs STATUS baselines; commit v0.6159 (Integrate) + v0.6160 (DSolve), tags

## Review
- ctest -LE nightly: 587/587. check-messages, check-c99 green. leaks: 0.
- DSolve corpus: 65/66 gates green; §2.2.16 red with the same pre-existing 1508/1582 records (documented in DSOLVE_PLAN, red on main before).

# DSolve: the next 1000 of Nasser's corpus, §2.2.56–§2.2.65 (problems 5501–6500), from 2026-11-03, v0.6147

Plan: ~/.claude/plans/let-s-continue-our-implementation-sequential-nebula.md
Two batches of 500: A = M84–M88 (§2.2.56–60), B = M89–M93 (§2.2.61–65).
HEAD reference: per-record TSVs of all 61 older corpora on the v0.6147 harness (scratchpad), for A/B.

- [x] A1 corpora DE_examples_2256..2260.m generated (500 scalar, 0 IVP), parse OK, check-corpus-indvar green
- [x] A2 baseline: 394/500 (88/56/86/72/92), 0 FAIL; converter fixes (a2Csc, b1x glue, \operatorname juxtaposition, nested arbfun placeholder)
- [x] A3 triage: ChangeOfVariable families (lead), polynomial-coeff special forms + reductions + Riemann-P (agent), first-order polynomial-in-p (agent)
- [x] A4 fixes: IVP local branch v0.6148, ChangeOfVariable v0.6149, ParametricQuadrature & co v0.6150, SpecialFunctionTransform / KnownSolutionReduction / SF screens v0.6151–53, PolynomialGCD + Integrate v0.6154
- [x] A5 gates, reports, README/STATUS, DSOLVE_PLAN M84–M93, changelog, lessons
- [x] B1 corpora 2261..2265 (converter: \operatorname juxtaposition, nested arbfun placeholder, Sqrt shredding); baseline 311/500
- [x] B2–B5 nonlinear reductions v0.6155, RiemannP + RationalSubstitution v0.6156, Kovacic budget v0.6157, v0.6154 regressions v0.6158; gates and docs

## Review
- Batch A 388 → 458/500 (v0.6147 base), Batch B 311 → 385/500 (v0.6149 base): 699 → 843 / 1000, 0 FAIL in 66 corpora.
- Per-record A/B v0.6158 vs v0.6147: +342; the main FAIL (2.2.1-71) fixed; 4426/4727 flutter; 5227 open (correct implicit answer, harness verify budget).
- Open: 5227; §2.2.16 gate red before the campaign (1582 verifier); TC-abort leak of the DSolve problem struct; 5869 basis simplifier.

# FeynCalc speed campaign: Mathilda >= 10x the reference kernel (from 2026-11-01, v0.6117)

Plan: ~/.claude/plans/let-s-continue-our-dev-tranquil-bentley.md
Metric: the geometric mean, over .test files, of T_ref / T_mine, for ids passing in both runs.
Both kernels run per-dir with `python3 tools/check_feyncalc.py --per-dir --compare-timing <wl dir>`
(writes packages/feyncalc/harness/TIMING.md). Quick loop: `python3 tools/feyncalc/bench_fc.py --ref-cache <saved>`.
Profiling: `MATHILDA_DISPATCH_STATS=1` (per-head dispatch, distinct exprs, epoch resets), and `sample <pid>`.

- [x] P0.1 AbsoluteTime[] sub-second (it quantised every harness timing to whole seconds) -- v0.6118
- [x] P0.2 harness microsecond timing + --compare-timing / TIMING.md; bench_fc.m/.py -- v0.6118
- [x] P0.3 reference timing run (WL 281 s wall, 100%); baseline v0.6117: corpus 0.414x (files), micro 0.30x
- [x] P1.1 matcher by-pointer def/attribute lookups (symtab_node_def) -- 15-20%
- [x] P1.3 Orderless scratch once per call -- 15-25%
- [x] P1.x Block restore/entry precise invalidation (was a global epoch reset per Block exit)
- [x] P1.x dependency-recorded fixed points + no-fire memo (Pair: 98k dispatches over 106 distinct exprs) -- micro 0.30x -> 0.66x
- [x] full ctest + corpus per-dir correctness + timing after the evaluator round (v0.6119): pass set identical
      (13214), corpus 0.414x -> 0.734x, total compute 1740 s -> 419 s (ref 272 s), wall 1540 s -> 377 s at --jobs 10
- [x] system-wide strcmp -> SYM_ sweep: 1137 sites / 113 files (v0.6120); corpus geomean 1.07x on a quiet machine
- [ ] decide: 30 Global-named literals kept as strcmp (FractionBox, SqrtBox, PositiveIntegers, CompositeQ, ...)
- [x] P1.2 (v0.7008) pattern predicates per stored rule (pat_is_literal / pat_has_optional ~8%)
- [ ] re-profile: what dominates now (sunF, paveReduce, contractLC are the worst micro ratios)
- [x] P2 round 1 (v0.6121): per-slot dispatch keys (Pair 36 -> 1 try/call; DummyIndexFreeQ 8.1 -> 2.8 s),
      no foreign-call group spans under Flat (Contract-ID23 9.9 -> 0.49 s, ref 0.45; MatchQ[2 x y, y_^n_. x] now False),
      FreeQ pointer walk for atom/_h/Alternatives forms;
      corpus 1.072x -> 1.157x (total 315 -> 261 s, ref 272 s), micro warm 1.00x -> 1.09x
- [x] P2 FactorList2 Check (v0.6122): prime-power trial division in Simplify (33M divisions/pass) -> exact roots;
      Together/Cancel exponent generators when exponents differ by an integer. RegularizeDivergence-ID2 6.5 s -> 6.5 ms
- [ ] Together[1/(x^e - 1) + 1/(x^e + 1)] left uncombined (reference: 2 x^e/((-1 + x^e)(1 + x^e)))
- [ ] Together pulls generator content like the reference: x^e (1 + 2 x)/(1 + x)
- [x] P2 OptionValue injection rebuilt every bound argument (fresh nodes, no stamps): path copy (v0.6123);
      DummyIndexFreeQ-ID5 2.8 -> 0.88 s (ref 1.27), corpus 1.157x -> 1.296x, total 257 -> 206 s
- [x] P2 (v0.6124) Block/Dispatch/With pure + frame-scoped Block bindings + held args out of INERT (FCI in DiracChain's condition);
      UpValue outer-head key (SPD Set upvalues); Det minor memo. Corpus 1.296x -> 1.443x, total 206 -> 188 s
- [x] Inverse: num/den kept as quotient; small exact matrices via memoised adjugate (v0.6125); corpus 1.456x, total 184 s
- [ ] AbsoluteTime/N taint frames (FCPrint timing inside scoped-condition bodies); Module not pure (ModuleNumber)
- [ ] OptionValue::nodef not emitted for an unknown option
- [ ] memoized NonCommFreeQ repeat call on a 50k-term sum ~5 ms vs 20 us (literal DownValue lookup: hash + deep compare)
- [x] FindDivergences flake = Simplify not splitting (a b)^c for assumed-positive a (v0.6126); +3 never-passing ids
- [ ] Refine[(-la^4)^s, la > 0] -> (-1)^s la^(4 s); FullSimplify same split
- [ ] OptionValue in bound args still rewritten when the template mentions OptionValue (inject into template before binding)
- [ ] P2 TdecGrc-ID3 TIMEOUT (ref 29 s); FCFeynmanProjectiveQ-ID2 1.05 s vs 0.04

# DDI Vol. 1: close the remaining open cases (2026-10-31, from v0.6100; updated 2026-11-01 at v0.6112)

Plan: ~/.claude/plans/let-s-stress-test-both-synchronous-valiant.md (supersedes the P-items below where they overlap)
Standing rules: valid for all complex x; PossibleZeroQ over Complexes is the only verifier (a PZQ false negative = fix PZQ);
no time caps on an explicit Method; one commit + tag per fix; don't edit ParallelMixed.m or rebuild ./Mathilda during a corpus run.

**Where we stand (v0.6112, tests/data/ddi_vol1_report.json):** Trager or PMT decides 664 of 803 (FriCAS 528); PMT 564, Trager 415;
0 wrong. Known conflicts: inverse_function_3 (iii) BOOK-CONFLICT, multiple_radicals_0 (vi)-inst DISAGREE (FriCAS's "NONELEM" is an unevaluated return).
**139 open:** 71 PMT declines + 68 timeouts; book says 122 elem, 5 nonelem, 12 unlabelled; FriCAS decides 54 of them (50 ELEM), times out on 83.
90 are parametric, 64 of which have a decided -inst twin. By family: nested_radicals 71, generalised_gunther 16, chebychev 10,
inverse_function 8, euler 8, multiple_radicals 6, laurent_poly_subst 5, rational_subs 5, other 10.

- [x] W1 PolynomialLCM with parameter-rational coefficients (poly.c) -- 5 "solution does not verify" (v0.6101, +5)
- [x] W2 own-radical back-substitution for every back rule (generators, Euler w, Y, nested) -- 38 "verification failed" (v0.6102, +35)
- [x] W3 shared KummerRadicals.m; Trager splits composita; PMT pieces via Trager first (v0.6103, Trager +47, PMT +17); book conflict: multiple_radicals_0 (vi)
- [x] W4 kernel + conic-in-x^k substitution pre-pass (v0.6105, +35: 23 certificates, 12 answers); PZQ real-band screen v0.6104
  - [ ] AlgebraicPoint in eulerStep for a conic with no rational point (nested 13/17; old P3b)
  - [ ] nested 11 (x^4 conic with a pending outer root) still times out
- [x] W5 parameter constant field in PMT -- conic path v0.6106 (+30), FLINT RowReduce over Q(params)(radicals) v0.6107-08,
      parametric Solve fix v0.6109, norm-search logands over Q(params) v0.6110 (+34), PZQ machine screen in doubles v0.6111,
      monomial / two-point Kummer substitutions v0.6112 (+74). 490 -> 564 PMT since v0.6105.
  - [ ] 52 parametric timeouts left: profile (m = 4 Together blow-up in the ansatz, multmeth-m1, gg_*, nested_*) -- folds into W7
  - [ ] 17 "no solution within bounds" (chebychev 5, nested 10 parametric pieces): bounds / generic ansatz over Q(params)
  - [ ] 6 "certificate withheld: transcendental constants": a generic non-elementarity proof over Q(params) (needs every bound proved generically)
  - [ ] 4 "residue class lost: no places over the prime for a root of the residue" (parametric residues)
- [ ] W6 general-genus torsion realisation via a Trager adapter (5 "needs torsion realisation (milestone iii)" + 1 partially ramified prime);
      PMT {p, pts, taus} -> Trager divisor -> torsionOrder/jacOrder/principalGenerator -> log terms
- [ ] W7 timeouts: $PMProfile flag timing each iPIM stage; group the 68 timeouts (52 parametric, 16 numeric: nested 9 (i)-(v)-inst,
      nested 3/10/11/12/14/17/19, inverse_function 2 (v), timofeev 3 (v)) by dominant stage and fix by algorithm; Trager P4c (2 timeouts)
- [ ] W8 Trager over Q(params) (47 Trager declines "radicand is not a rational function over Q"; 6 "algebraic constant in the integrand")
- [ ] W9 general curves: primitive element + integral basis for F(x, y) = 0 (38 PMT "tower construction failed", 80 Trager "nested radicals":
      roots nested over non-conics such as Sqrt[x^4 + 1] inner; inverse_function 2, chebychev 2) -- separate plan
- [ ] W10 close-out: full rerun with FriCAS; regenerate docs/notes/ALGEBRAIC_INTEGRAL_PERF.md (tools/ddi_report.py) with before/after vs v0.6087
      and v0.6100 plus the Mathilda-vs-FriCAS timing table; build and send the PDF; review section here; memory update
      (PMT parameter field, substitution pre-pass, two-point Kummer)

Carried over from the earlier stress-test list (below), still open:
- [ ] P2b answers whose intermediate radicand lies ON its cut across a real interval are numerically fragile (multrad_0-ii-inst): prefer forms off the cut
- [ ] P2c power-free radicands before choosing m
- [ ] P2d remove the internal numeric fallbacks now that PZQ is the sole verifier (Trager spotCheck/numericZeroQ, PMT branchUnit)
- [ ] P2a complex-point verification in tools/trager_fricas_stress
- [ ] P3c partial ramification (if W6 does not cover it)

Housekeeping:
- [x] ctest -LE nightly: two failures predating this work (mixed_numericalize_tests, match_exhaustive_observe) -- triage
  (2026-11-02: both were cwd-relative .m paths assuming tests/build/; fixed in the test + absolute corpus paths for all 14 CMake corpus args; 4/4 pass via ctest)
- [x] MEMORY.md is over its size limit (24.7 KB of 24.4 KB): shorten index lines
  (2026-11-02: 26.5 KB -> 22.3 KB; five tooling lines moved to memory/index_tooling_verification.md)

# DDI Vol. 1 stress test: fix every bug/deficiency found (2026-10-30, v0.6087+)

Plan: ~/.claude/plans/let-s-stress-test-both-synchronous-valiant.md
Standard: antiderivatives valid for ALL complex x; one commit + tag per fix; no PMT time caps.

- [x] P0 baseline report docs/notes/ALGEBRAIC_INTEGRAL_PERF.md/.pdf (PMT rerun, reclassify), commit v0.6087
      (PMT budgets off on explicit Method, eulerStep Return-in-With fix, harness/corpus/report)
- [x] P1a Series: fixed pad loses k orders at a k-th order pole, short result returned silently (series.c)
- [x] P1b PMT gate on positive evidence (fac local, Hold/Temporary, reclim Check, C overflow flag)
- [x] P1c FLINT qqbar zero^(-n) guard + FLINT throw hook (no kernel abort)
- [x] P2a complex-point verification in harnesses (ddi_stress; trager_fricas_stress still TODO)
- [~] P2b drop branch-cut acceptance DONE (v0.6093 PZQ gate, x in Complexes); own-radical fallback DONE v0.6096 (+32 PMT); TODO: answers whose intermediate radicand lies ON its cut across a real interval are numerically fragile (multrad_0-ii-inst) -- prefer forms off the cut
- [ ] P2c power-free radicands before choosing m
- [x] P2d PossibleZeroQ is the sole verifier (PZQ deep-cancellation fixed v0.6091, harness PZQ-only; Trager/PMT internal numeric fallbacks still to remove): triage 77 PZQ=False verified answers (24 Trager, 53 PMT), fix PZQ per
      class, then remove numeric fallbacks (Trager spotCheck/numericZeroQ, PMT branchUnit, harness numeric acceptance)
- [x] P3a u = x^k pre-pass (v0.6095; its sub-answers were all rejected by the Temporary gate until v0.6098: +5)   - [ ] P3b eulerStep AlgebraicPoint fallback   - [ ] P3c partial ramification (if needed)
- [ ] P3d PMT timeouts: $PMProfile, fix dominant stages algorithmically
- [x] "tower construction failed" (151 DDI declines, all BuildTower::radicals): 70 root-on-conic, 41 flat products, 40 other nested
  - [x] v0.6097 Euler step before rootNormalize's generator split + RationalSqrt for parametric conics: 56 towers build, +19
  - [x] v0.6099 KummerSplit / KummerIntegrate for flat radical products: 22 of 41 decided (21 + 1 certificate)
  - [ ] nested 13/17: conic without rational point -> P3b (algebraic point in eulerStep)
  - [ ] parametric pieces declining "no solution within bounds" (chebychev 5 params, nested 10 params) -> P3d bounds
  - [ ] 40 roots nested on non-conics (x^4 + 1 inner): general curve, the Trager Phase-5 plan
- [x] P4a Trager routing (rational/number-field rational done v0.6094; radical + algebraic constant needs NF constant field -> with P4b)  - [ ] P4b Trager over Q(params)  - [ ] P4c Trager timeouts
- [ ] final full rerun, before/after report, PDF
- Follow-up plan: Trager for general algebraic function fields (nested / multiple radicals)

# Trager: remaining slowdowns via FLINT` polynomial-matrix kernels (2026-10-30, v0.6084)

Plan: ~/.claude/plans/let-s-look-into-and-happy-perlis.md

- [x] P1 .m fixes: gcd idealReduce over NF, hnfModDet in jacReduce (NF), pseudo-random twoGenerators,
      sequential mod-q check in torsionOrderSpec (A + 2B multiplications)
- [x] P2 FLINT`PolynomialHermiteForm (DeterminantMultiple / Products / Denominator), DetAdjugate (Products),
      WeakPopovForm, QuotientRemainder, ExtendedGCD, FieldGCD (modular over Q(theta)) + .m dispatch
- [x] torsion screen (N delta-bar at 3 further good primes) -- closed the order-21 cases
- [x] P3 residue-field tower (residueFieldTower / factorOverField / extendFieldByRoot)
- [x] user correction: no search caps (MaxFieldDegree, crude cut-off, MaxTorsionSearch, MaxPrimes, ShiftBound,
      HermiteMaxIter -> derived); growing BSGS
- [x] P4 tools/trager_profile.m; conditional L-polynomial step NOT needed (max former-timeout time 23 s)
- [x] P5 test_flint_polymat (push), trager_torsion_stress (nightly), suite extensions, corpus torsion-heavy,
      leaks clean; FriCAS stress rerun
- [x] P6 docs (flint.md, calculus.md), changelog, lessons, version 0.6084

# Trager: reduced divisor classes and performance vs FriCAS (2026-10-30, v0.6083)

- [x] Jacobian.m: single-place frame, Popov reduction, canonical keys, BSGS, compact generators
- [x] spec-based torsion (Pinf / R0 references), O(log) second-prime check
- [x] Hensel-lifted residue powers, HNF mod det, two-generator addends, gcd idealReduce
- [x] sum-form verification; real form with atom Together and machine sign sampling
- [x] tests: test_trager_jacobian.c (79), suites updated; FriCAS stress rerun
- Open: 10 stress timeouts (residue splitting fields of degree 6-20 force primes ~150-430);
  1/((x-2)(x^3+1)^(1/3)) and x/((x-2)(x^3+1)^(2/3)) (genus 1, cubic residue field, order 21).

# Trager (simple radicals) + Kauers log heuristic as .m Integrate methods (2026-10-29)

Plan: docs/notes/TRAGER_PLAN.md (copy of ~/.claude/plans/i-want-to-use-proud-sparrow.md)

- [x] T1 docs/notes/TRAGER_PLAN.md + todo; probe Modulus support of polynomial builtins
- [x] T2 Phase 0-1 port (Common, Validate, Reduce, Genus, Basis, Arithmetic) + test_trager_phase0, test_trager_basis_arith
- [x] T3 Shift + Hermite + test_trager_shift_hermite
- [x] T4 Residues + test_trager_residues
- [x] T5 Normalize/HNF (field-generic), Divisor, PrincipalGen + suites
- [x] T6 TorsionModP (Ch 6 §2-3) + test_trager_torsion
- [x] T7 TragerLogTerms, KauersLogTerms, LogToArcTan, Reassemble, Pipeline, Surface + suites
- [x] T8 integrate.c glue: Method -> "Trager" / "TragerKauers", docstrings, test_trager_integrate; version bump
- [x] T9 FriCAS stress harness + corpus (nightly), triage, BASELINE
- [x] T10 docs/spec calculus.md, changelog, review section, lessons

### Review (v0.6082)
- Design change from the plan (recorded in docs/notes/TRAGER_PLAN.md): the y^i components are integrated separately
  ([T] Appendix A). Residue divisors are then exact two-generator ideals, so there is no branch-place hack.
- Engines:
  - Trager: Q-basis over a small splitting field, else per Galois orbit over Q[Z]/(q), with fallback to the
    Q-basis construction.
  - TragerKauers: Groebner heuristic, verified exactly by traces.
- Tests:
  - 9 unit suites, about 1,950 assertions, all pass, each under 60 s.
  - FriCAS stress over 360 integrands: Trager 180 agree-elem / 132 agree-nonelem / 3 Mathilda-only /
    0 FriCAS-only / 0 wrong / 0 disagree; Kauers 58 FriCAS-only, its baseline.
- Fixed along the way:
  - Definite integrals with an ArcTan-of-quotient antiderivative now go through the Newton-Leibniz jump guard.
  - The LinearSolve FLINT-path leak.
- Open:
  - Large torsion powers over cubic or larger residue fields (1/((x-2)(x^3+1)^(1/3)), order 21).
  - Genus >= 2 torsion searches for index 5/6 radicals: needs divisor reduction, [T] Ch 6 Sec 3.
  - .m number-field arithmetic speed (an index-6 genus-0 case takes about 25 s).

# Polynomial ideals on FLINT: GCD, LCM, GroebnerBasis, PolynomialReduce, Eliminate, CAD (2026-10-28)

Plan: ~/.claude/plans/let-s-continue-our-performance-agile-creek.md

- [x] P0 benchmarks/122-polynomial-ideals (.m/.mac/.gp; four systems), baseline
- [x] P1 PolynomialGCD / PolynomialLCM (v0.6077): one FLINT front for every arity, Modulus multivariate (both heads),
      zero arguments, E^(k u) generators; keep the LCM fold shape (fewer-term quotient)
- [x] P2 FLINT Groebner engine (v0.6078; Lex over Q zero-dim by DRL -> certified modular FGLM) (fmpz_mpoly / nmod_mpoly, Gebauer-Moeller + sugar), gb_compute dispatcher used
      by GroebnerBasis, Eliminate, Solve, NSolve, solvemod; Modulus with elimination variables
- [x] P3 PolynomialReduce on FLINT for Lex/DegLex/DegRevLex (v0.6078); Eliminate monomial-factor bug fixed
      (Modulus PolynomialReduce stays on gfp_divmod: no benchmark row, deferred)
- [x] P4 CAD (v0.6079): SOS witness exit, no bound Simplify, ball arithmetic before exact algebraic signs
      (the profile showed lifting, not projection, so Discriminant/native projection were not the lever;
      open: n-variable lift (umbrella 249 vs 21 ms), quartic declines at a degree-48 algebraic fibre)
- [x] P5 iterate on 122 (v0.6080): 37 AHEAD / 2 SLOWER / 1 CHECK-FAIL, ahead of Maxima and PARI on every case;
      the three remaining rows are explained in benchmarks/122-polynomial-ideals/README.md
- [x] P6 docs, changelog, docstrings, versions/tags (v0.6077-v0.6080), memory

Open (outside this task): Solve's parametric Root bodies keep unevaluated `1 x` coefficients
(Solve[w^3 + x^2 w^2 + x^4 - 4 w^2 == 0, w] -> Root[1 #1^3 + 1 #1^2 x^2 ...]).

Baseline wrong answers / gaps found by 122 (fix in the phase that owns them):
- Eliminate[{x^2+y+z==1, x+y^2+z==1, x+y+z^2==1}, {y,z}] drops the factor x^2 (gb_poly_strip_monomial): the root
  x = 0 (point (0,0,1)) is lost.  P3.
- PolynomialLCM[x^2-1, x-1, Modulus->5] -> (-1+x^2)(Modulus->5): the option is multiplied in.  P1.
- PolynomialLCM[p, 0] -> p (should be 0); PolynomialGCD[0, 0] -> 1 (should be 0).  P1.
- PolynomialGCD[E^(2x)-1, E^x-1] -> 1 (should be -1+E^x).  P1.
- PolynomialGCD / LCM with Modulus and several variables: unevaluated.  P1.
- CylindricalDecomposition[x^4+y^4-3xy+x<1, {x,y}] unevaluated (degree-12 projection).  P4.
- GroebnerBasis katsura-4 Lex does not finish in minutes (other systems 27-61 ms); cyclic-6 DRL > 60 s (0.24-2.9 s).  P2.

# Together / Cancel / Apart review, FLINT-native pipelines, 5-engine shootout (2026-10-28)

Plan: ~/.claude/plans/similar-to-our-recent-declarative-turtle.md. Trig -> True is LOW priority (last, optional).

- [x] P0 benchmarks/98-rational-shootout (Mathilda / reference / Maxima / SymPy / PARI), independent verification, baseline REPORT, per-stage profile
- [x] P1 seeded stress driver tests/test_rational_stress.c + correctness fixes (Apart Q-loss, RowReduce shape, head checks; threading asymmetry; ratcanon vs Extension)
- [x] P2a conversion layer (var hash, binary pow, Plus-as-polynomial, ctx cache, direct output)
- [x] P2b Together/Cancel single classifier dispatch, no duplicate detector walks
- [x] P2c Apart FLINT pipeline: Q (raw input), Q(params) via gr fmpz_mpoly_q, Gaussian/Extension via nf
- [x] P2d options: Modulus for all three, messages, Trig -> False accepted (v0.6072); (low) Trig -> True still open
- [x] P2e FORM PARITY (user decision 2026-10-28: match the reference): Together/Cancel denominators as a product of a
      gcd-free basis of the input denominator factors (not a full factorisation; a lone factor is left alone),
      integer content in front of the denominator, numerator = content x expanded primitive part; Apart terms with the
      content extracted ((-202 + 13 x)/(529 (5 + 3 x^2))).  Probe the rule in w3-style scripts first and re-baseline tests.
- [x] P3 perf from the report; guard Integrate/DSolve/Simplify corpora
- [x] P4 docstrings, spec, changelog, flint-offload.md, version/tags, lessons + memory
- [x] P5 factored form at user level by default (v0.6073); Maxima as a fifth weekly system + experiment 121 (stress sizes)
- [x] P6 gaps from 121: inner-sum squarefree and linear-denominator gcds (v0.6074); canonical certified output,
      dense one-variable sums (v0.6075)
- [x] P7 regressions vs v0.6072 found by the closing shootout (tog-mod, can-mod, tog-gauss): Modulus one variable on
      the gcd-free-basis form (no factorisation; matches the reference on 27/28 probes), numbers under Modulus,
      Gaussian single-piece and linear-pair shortcuts, huge-degree abort declined (v0.6076)

## Review (2026-10-28)

- Versions v0.6072-v0.6075. A factored rational-function engine in FLINT (`src/poly/ratfun.c`), with Modulus for all
  three heads, the factored output form at user level, and Apart over Q(params) natively.
- Shootout (`benchmarks/98-rational-shootout`): Mathilda fastest or within 1.2x on every Cancel/Apart family over Q,
  Extension, Gaussian and Modulus Together. Remaining gaps: small-input overhead (can-small, ap-param small,
  tog-telescope) and nested fractions (2x Maxima).
- Weekly job: Maxima column; experiment 121 has Mathilda ahead on 11 of 12, behind only on nested depth 32
  (0.15 vs 0.071 ms).
- Open:
  - Trig -> True.
  - The nested-fraction denominator form (a reference splits it against deeper denominators).
  - Dense univariate factors throughout `Rf`, to close the nested gap.
  - Cold sympy timing in the other group-A `.py` halves (flagged to the user).
  - Modulus with several variables: still factors the denominator mod p; the reference's normalisation there.

# Factor review, option parity, 4-engine shootout (2026-10-27)

Plan: ~/.claude/plans/let-s-do-a-thorough-floofy-peach.md. Trig -> True is LOW priority (last, optional).

- [ ] P0 benchmarks/99-factor-shootout (Mathilda / reference / PARI / Maxima [/ SymPy]), independent verification, baseline REPORT
- [ ] P1 reviews + seeded stress drivers: (a+b) FLINT uni/multi bridges, (c) pre-stages, (d) Trager Extension, (e+f) no-FLINT fallback + FactorList/SquareFree/Terms family
- [ ] P2 correctness fixes (each with a regression test first)
- [ ] P3 options: single-pass parse, Factor::optx, Modulus (0 = Q, ::modp, any position, multivariate nmod/fmpz_mod), GaussianIntegers, multivariate Extension, forwarding in FactorList/FactorSquareFree/IrreduciblePolynomialQ
- [ ] P4 performance from the shootout report (fast entry, single-pass conversion, direct result build, FLINT squarefree, Trager norm via resultant)
- [ ] P5 docstrings, spec, changelog, version/tags, lessons + memory
- [ ] (low) Trig -> True

# Symbol table: outstanding items after v0.6057 (2026-10-27)

Baseline (v0.6057, same machine; reference = local 14.0 kernel):
| | Mathilda | reference |
|---|---|---|
| #112 generation n=14 | 2.42 s | 6.52 s |
| Cases+Union | 0.39 s | 0.68 s |
| peak (MaxMemoryUsed) | 125.7 MB | 101.8 MB |
| skeleton n=14 | 0.51 s | 0.63 s |
| Module loop 1e5 / rule+Module 1e5 | 0.147 / 0.169 s | 0.208 / 0.222 s |
| 200k escaped-then-dropped locals inside ONE Do | +49.6 MB | +0.002 MB |
| 200k closures (Module + Function) inside ONE Do | +41.4 MB | +0.002 MB |
| 400k non-escaping locals (graveyard names) | +9.4 MB | ~0 |

- [x] A. Free reclaimed locals' names (v0.6058): audit found CompiledFunction.arg_names (now pinned by a params
      List), two globals a TimeConstrained unwind abandoned (restored in tc_run_guarded), the pack-diag table (copies)
- [x] B. Nested sweeps (v0.6058): evaluate() sweeps once the queue reaches 4096 / 2x survivors; 200k in-loop
      escapes +49.6 -> +0.9 MB.  548/548 unit suites; 34 suites clean under ASan with MATHILDA_TEMP_SWEEP_EAGER=1
- [x] C. #112 peak memory (v0.6059): result held 5.4 nodes/term (private Times head symbol + coefficient per term);
      one canonical node per SymbolDef + shared small ints [-256,1024]: peak 120 -> 94 MB (ref 102), gen 2.50 -> 2.29 s
- [ ] dsolve_tests t_system_varcoeff flaked once under ctest -j10 (PossibleZeroQ got List[True, True]: DSolve answer shape
      changed under load; 40/40 standalone OK). Not investigated -- timing/state dependent
- [x] Head[CompiledFunction[...]] unevaluated, [[0]] and _CompiledFunction too: expr_head + blank_head_matches ; v0.6060
- [x] Tests (test_modular.c reclamation cases, test_expr_sharing canonical nodes), docs, v0.6058 + v0.6059 tags

# GitHub issues #112 / #113 / #114 (2026-10-27)

- [x] #113 Together on a denominator-free sum: expand (and re-evaluate) the combined numerator when lcm_den = 1 ;
      Cancel's embedded-rational gate no longer walks into exponents (y^(1/(a-1)) is one generator) ; v0.6050
- [x] #114 Factor over Q(I): factor_degree_one concludes irreducible when gcd(L, C) = 1 (indeterminate vars only) ;
      Gaussian FLINT zero test (I -> tau, deg_tau <= 1) ; 63 s -> 26 ms ; v0.6051
- [x] #112 rb_rec shares unchanged subtrees ; Expand estimates once (child bounded) + hash-screened kernel table ;
      Union hash-dedupe then sort ; Cases `_h` head test ; Echo + EchoTiming ; v0.6052
      n=14: generation 24.1 -> 18.8 s, Cases+Union 3.62 -> 0.88 s, MaxMemoryUsed 462 -> 224 MB (same machine, A/B)
- [x] #112 round 2 (v0.6053): INERT fixed points (symbolic stamps survive unrelated bindings), Plus/Times
      self-certified fixed points, adaptive run-merge Orderless sort, Times opaque fast path, Expand no-op for
      expanded input, empty-env replace_bindings, Cases `_h` match, intern pointer cache, Block restore fix.
      n=14 generation 18.5 -> 4.5 s, Cases+Union 0.84 -> 0.33 s (same machine A/B)
- [x] #112 follow-up: FLINT expansion with opaque kernels as generators (v0.6054; gated on real multiplication)
- [x] #112 per-call overhead (v0.6055): Sum enumerates ranges <= 10^6 (closed form on a symbolic index was WRONG for
      structural bodies), probe reused as first term (body evaluated once per index), integer index step,
      symtab stored hashes + doubling table. Generation 4.7 -> ~3.2 s.
- [x] Reclaim Module locals (v0.6056): +111,005 -> +9 symbols per trace, 548 -> 50 B per Module call
- [x] Rest of docs/notes/SYMBOL_TABLE_IMPROVEMENTS.md (v0.6057): ordered iteration, single copy per changed path + stack buffers, single interning per local; symbol ids declined on measurements
- [ ] Factor over Q(I), univariate: Factor[x^2 + 2 I x - 1] should be (I + x)^2 (pre-existing gap)
- [ ] Cancel numerator form: Mathilda expands the quotient numerator ((1 + a) y -> y + a y); the reference keeps it

# Test-suite drift: 42 failing registered tests (2026-10-26)

Inventory (ctest on main at -O2; assert binaries re-run with NDEBUG so every FAIL prints): ~37 individual
failures behind 42 tests. Root cause of the drift: CI only compiles; nothing runs the suite. Rule for every
item: confirm the failure, then decide CODE BUG vs STALE EXPECTATION from first principles (derivation +
numeric check), never from another system's output; a stale expectation is fixed only after the new form
is shown equal (or the new behaviour shown right).

## W1 Wrong answers (first)
- [x] integer_assume_simplify: unsound for real n -- three root causes (prov_pos real exponent, Reduce complex
      inequalities, mod-2 even-coefficient early return) ; v0.6027
- [x] sf_machine_error: Erf of a huge complex argument dropped its imaginary part; erf = 1 - erfc via arb ; v0.6029
- [x] numeric: N[expr, p] adapts its working precision until p digits settle ($MaxExtraPrecision, N::meprec) ; v0.6031
- [x] fit: NumericSpec.contagion was stack garbage at 30+ sites; moved to file-static state ; v0.6028
## W2 Capability regressions
- [x] integrate_diffunderint: the inner integral is now ConditionalExpression[1/(1+a), Re[1+a] > 0]; the stage carries the
      condition (plain under a > -1, decided by Refine) -- 3 expectations were missing the convergence condition
- [ ] DSolve: 31 corpus cases over baseline in 17 sections (per-case diff vs ce03e99d 2026-10-18), dsolve_tests
      t_m37_abel_air, dsolve_m61 (Bessel family), dsolve_m34 (cubic series), dsolve_m63 + corpus 2.1.2 timeouts
## W3 Behaviour changes to judge
- [x] packed_list (5): stale -- explicit ToNDArray/ToPackedArray widens by design (c47229b8, 2026-09-03); automatic
      packing stays lossless (now asserted); Apart print form
- [x] ndarray_linalg (4): Chop's exact 0 is its documented semantics (92453b91); Eigenvalues[NDArray] -> NDArray (convention);
      REAL BUG fixed: Equal/Unequal left a visible NDArray vs List unevaluated
- [ ] plot3d (4): polygon counts (18 vs 9) for PlotPoints -> 4, MaxRecursion -> 0
- [x] expint_machine: numeric value verified by quadrature (v0.477 mixed-argument numericalize); risch_transcendental (2):
      inexact-base antiderivative verified by differentiation, inexact-out as the test intended
- [x] flint_bridge: Factor print form under canonical order
## W4 Print-form drift (verify equality numerically, then update)
- [x] normalize, legendreq (2), stats, simp (2), trigexpand, ml_dist: forms proven equal (symbolic + numeric); LegendreQ[1/2, 5.]
      verified against Legendre's ODE and 30 digits; FullForm now prints every digit of a machine real
## W5 Timeouts (profile, as NMinimize)
- [ ] simp_sf_airy (Struve, known 22 s), mathar_regression, mathar_definite_corpus, dsolve_m63, corpus 2.1.2
## Found along the way (not test drift; separate work)
- [ ] NOT IMPLEMENTED (unevaluated even on exact matrices): Eigensystem, MatrixExp, SingularValueList,
      CholeskyDecomposition, MatrixFunction, HessenbergDecomposition
- [ ] Simplify[Re[1 + a] > 0, a > -1] stays unevaluated while Refine gives True (Simplify should subsume Refine)
- [ ] Refine[ConditionalExpression[v, 1 + a > 0], a > -1] does not reduce to v; ConditionalExpression[v, c] - y does
      not combine to ConditionalExpression[v - y, c]
- [x] Integrate[E^Sin[x], x] spent the full 10 s ParallelMixedSpecial budget: not a missing certificate but a
      wrong tower (E^(r Tan[x]), r free -- trigStep's parity tests read a transcendental r as a coefficient) and
      ClassifyPrime on the free r never returning.  Both fixed (v0.6038): 10.2 s -> 0.66 s, dsolve_m34 passes
- [ ] Integrate[(1 + Cos[4] Csc[2]^2)/(1 + Cos[2 + Y] Csc[2] Csc[Y]), Y] at HEAD ignores TimeConstrained[_, 20]
      (> 10 min); with this batch it aborts at 20 s -- find which stage was not unwinding
- [ ] A rule whose RHS has a scoping construct binding a pattern variable is alpha-renamed:
      Function[{x}, b] /. Function[v_, w_] :> Function[v, w] gives Function[v$1, ..] (the danger set holds the
      pattern names for the Module-shadow case, A11).  Decide the intended substitution semantics.
- [ ] The message funnel has the General::stop template but does not cap repeats: a DSolve IVP fit prints
      Solve::ifun four times
- [ ] DSolve[{y'' + y'^2 + y' == 0, y[0] == 0, y'[0] == 1}] is -I Pi + Log[-2 + E^-x] (correct, principal
      branch) where Log[2 - E^-x] is the natural form: the general solution carries Log[E^-x - C[1]]
- [ ] Integrate`RischTranscendental[6^x/(6^x + 1), x] returned an UNVERIFIED 0 when Solve[{eq}, {x, y}] (one
      equation, several unknowns) solved instead of declining -- the stage trusts a Solve shape; it should
      diff-back verify (seen while trying the {eqn} unwrap for several variables; the unwrap is one-variable only)
- [ ] DSolve corpus 2.2.33-3275 (y y'' - y^2 y' == y'^2, y[0]==2, y'[0]==1) and -3277 (y y'' == y^3 + y'^2,
      y[0]==1, y'[0]==2) regressed at b3c5eb34 (v0.267): the general solution became the Tanh family
      -C[2]/2 + C[2]/2 Tanh[C[2](C[1]-x)/2], which meets these conditions only at complex constants (the old
      E^(C[2] x)/(C[1] - E^(C[2] x)/C[2]) fits with real ones); 3277's implicit form leaves C[2] unfitted
- [ ] The corpus prelude accepted a WRONG implicit answer for 2.2.37-3683 before v0.355 (residual 1.14 by the
      implicit-function rule) -- its implicit verify can be fooled; and 2.2.26-2524..2526's old implicit
      Riccati answers were wrong too (now declined, correctly)
- [ ] Exact's potential integral pays ParallelMixedSpecial's 10 s cascade budget to decline (2.2.8-753 at 10.6 s
      against the corpus' 8 s); recheck after the v0.6038 tower fix
- [ ] Element[x, dom] decides from $Assumptions during plain evaluation (simp_builtins.c builtin_element), so
      Block[{$Assumptions = Element[a, Integers]}, Refine[e, Element[a, Integers]]] passes Refine a True and
      $Assumptions itself evaluates to True.  Only assumption-aware functions should consult it; check what relies
      on the current behaviour before changing it (Limit works around it, v0.6044)
- [ ] Gruntz on Exp[Exp[PolyGamma[0, PolyGamma[0, x]]]]/x declines; with Series' coefficient-expansion threshold
      at 64 leaves (series.c so_normalize_radical_coefs) it answers 1/Sqrt[E] (correct) but in 109 s of Expand; the
      threshold is 128 for now.  A cheaper normal form than Expand for those coefficients would get both
- [ ] Refine[Tan[x] > 0, 0 < x < Pi/2] stays unevaluated though Refine decides Sin[x] > 0 and Cos[x] > 0 there
      (so Simplify[Log[Sin[x]] - Log[Tan[x]] - Log[Cos[x]], 0 < x < Pi/2] does not fuse); prov_pos derives Tan's
      sign from Sin/Cos facts but not from a box on x
- [ ] Root is HoldAll (src/root.c root_init), so its INDEX is never evaluated: k = 2; Root[#^2 - 2 &, k] and
      Table[Root[f, k], {k, 4}] stay symbolic.  Function holds its own body, so HoldFirst (or none) suffices
- [ ] ClassifyPrime[T, c] does not terminate for a constant c (TowerSpecialPlaces now filters constants out;
      the function itself should decline)
- [ ] dsolve_tests / m61 / m63 run 150-200 s (alarm raised to 400 s in each main); the costs are no-crash /
      implicit checks that were as slow at v0.350, and F1's Bessel quadratures now closing (2-15 s each)

## W6 Keep it from drifting again
- [x] CI job: .github/workflows/tests.yml -- `ctest -LE nightly` (unit suites) on push/PR, the full suite daily

# Dialog[] (2026-10-26)

Ground truth from the local 14.0 kernel (interactive mode, piped and pty): numbering continues from
the global $Line (+1), Dialog[expr] shows expr as the first dialog Out line, only an INPUT of the
form Return[] / Return[x] exits (a Return produced by evaluation does not), Return[] gives the last
line's value (a `;` line's value counts: `8;` then Return[] is 8), dialog lines are top-level
(Throw::nocatch, Break::nofwd, Abort[] -> $Aborted stay inside), prompts indent one space per level,
on exit numbering reverts, Options[Dialog] = {DialogProlog -> Null, DialogSymbols -> {}},
Dialog::optx / ::nonopt / ::lvlist leave the call unevaluated, $IgnoreEOF = False.

- [x] modular.c: C-side Block API (mth_block_enter/mth_block_leave), builtin_block refactored onto it
- [x] eval.c: exported eval_report_uncaught() (the top-level sentinel chain, used twice in evaluate_core)
- [x] src/dialog.{c,h}: session helpers ($Line / In / Out) moved from repl.c; reader/writer hooks;
      the dialog loop; builtin_dialog (HoldAll, Protected), options + messages, $IgnoreEOF,
      DialogSymbols/DialogProlog (Protected), docstrings, sym_names entries
- [x] repl.c: interactive reader (readline, add_history) and a stdin reader for -file; pipe mode none
- [x] tests/test_dialog.c (scripted reader + capturing writer): numbering, %, Return forms, EOF,
      $IgnoreEOF, $Epilog, $MessageList, DialogSymbols/Prolog order, nesting, Throw/Break/Abort,
      $Pre/$Post, Quit, bad options, Protected, no reader; valgrind/leaks clean
- [x] docs: control-flow.md, changelog, version bump + tag

Review: 26/26 dialog_tests; leaks --atExit 0 for dialog_tests and a -file script with nested dialogs;
evaluator / Block / Return / Catch-Throw / Abort / Goto / TimeConstrained / message suites pass;
interactive pty transcript matches the reference session line for line; check-c99, check-messages OK.
- [ ] Follow-up (pre-existing): the top-level REPL prints `Out[n]= Null` for `x = 5;` / `Print[..]` and stores
      Out[n] = Null for a `;` line (the dialog loop does neither); repl.c process_input could use the dialog's
      line handling
- [x] repl_hooks_tests: test_exit_requests_quit_with_status expected the input after Exit[3] to run (value is Quit[3]);
      the $PreRead test's stderr -> /dev/null -> /dev/tty restore hid every later FAIL line off a terminal
- [x] 14 more test files restored stderr with freopen("/dev/tty"): now test_stderr_redirect/restore (dup2) in
      test_utils.h, and test_symbol.c mutes via mth_msg_suppress_push/pop
- [x] 35 test binaries pointed stderr at /dev/null for the rest of the run: now test_mute_messages() (a whole-run
      Quiet frame), stderr stays open
- [x] nminimize_tests killed by the alarm(120) watchdog (171 s): the penalty path interpreted every constraint and
      its gradient (393f2767's active-set BFGS multiplied the iterations), and Abs' sent gradients to finite
      differences. Constraint programs registered (fm_progs_register), Abs' -> Sign in the solver gradient; 54 s ; v0.6026
- [x] test_fixed_charge_flow 33 s in nminimize_tests vs ~12 s standalone: the CMake test build had no -O (no build
      type); now -O2 -g by default (asserts kept). Full-suite A/B: 0 new failures, 4 fixed
- [ ] Follow-up (pre-existing, identical at -O0 and -O2): 42 of 417 registered tests fail on main -- 20 DSolve
      corpus/stress, 16 "Subprocess aborted" (numeric, simp, stats, fit, packed_list, ndarray_linalg, ml_dist,
      normalize, risch_transcendental, diffunderint, plot3d, sf_machine_error, legendreq, expint_machine,
      integer_assume_simplify, trigexpand), 3 SIGALRM (dsolve_m63_stress, simp_sf_airy, mathar_regression),
      2 Timeout (mathar_definite_corpus, dsolve_corpus_2_1_2), flint_bridge

# FeynCalc H1: named characters, test harness, first baseline (2026-10-24)

Plan: ~/.claude/plans/let-s-continue-our-feyncalc-humble-karp.md. Gap doc: packages/feyncalc/FEYNCALC_GAPS.md (local).

- [x] P1 named characters in source: WL classification table, lexer (letters/operators/constants/space), tests, docs ; v0.587 (full-suite A/B vs HEAD clean; match_stress_corpus 2000-deep case overflows only the unoptimised main test build)
- [x] P2 harness: tools/feyncalc/run_fc_tests.m, tools/check_feyncalc.py, make check-feyncalc
- [x] T2 Check/Quiet nesting, Quiet/Check message specs, named emission of legacy helpers ; v0.588 (A/B Release vs Release: one regression found and fixed -- Inverse::sing via an anonymous helper)
- [x] T3 assignment LHS pattern-free parts evaluated (h[y_ - 4]) ; v0.589 (Contract 67 -> 92 / 119)
- [x] T7 Cycles/PermutationGroup/GroupElements/Permute over a group ; v0.590
- [x] P3 first baseline (11362 pass, ~85% of runnable) + three triage agents (NCA+Tables, Dirac+Feynman, Shared+LoopIntegrals) -> FEYNCALC_GAPS.md §7
- [x] Batch 1 ; v0.591: -(x+y) sign distribution + flat-chain parse provenance (+ Root sign, negative coefficient under radicals, FactorList sign, series/FunctionExpand cancelling pairs), HoldPattern LHS, ::write, N-values, indexed iterators, valued pattern heads, OptionsPattern guard/binding, 2ep lexer. Full A/B Release vs Release clean except pre-existing Fit WorkingPrecision sequence bug
- [ ] Follow-up (pre-existing): Fit[..., WorkingPrecision -> 24] returns the exact fit after a WorkingPrecision -> Infinity call in the same session
- [ ] Follow-up: positive non-reducing coefficient under radicals (Sqrt[12 a] -> 2 Sqrt[3] Sqrt[a] in the reference)
- [x] WL reference run of the harness (--per-dir --binary wolframscript): 13412/13412 runnable pass, 235 s -- the harness is faithful; per-dir is the comparison mode (FeynCalc caches across tests)
- [x] Batch 2 ; v0.592: Sequence splice only at pattern-variable sites, nested option lists (OptionValue/OptionsPattern; fixed the LeviCivita loop v0.591 exposed), Coefficient negative orders / denominator terms / expand only in the form; TimeConstrained unwinds only at a safe point (grace for the evaluator poll, then a frame-pointer check that no frame is inside libc) -- the Lorentz directory died with SIGILL after a timeout, losing 880 tests (now 1738/1812)
- [ ] O1 canonical order (src/sort.c expr_compare rewrite, worktree o1wt): numbers by value (complex: re, |im|, sign), Times > Power > Plus compared as polynomial terms from the last factor, atoms before compounds, strings before symbols, symbol collation, head/length/args. Random corpus 400/400, held-out 567/569 (2 misses are evaluation differences). Full-suite A/B and expectation triage against the reference pending
- [ ] Follow-up: DummyIndexFreeQ on a 50000-term sum: 25x the reference -- re-evaluation churn (Block bumps the eval clock, the big Plus is re-walked per call) and matcher speed
- [ ] Follow-up: Infinity / ComplexInfinity / -Infinity are symbols / Times[-1, Infinity] here, DirectedInfinity[...] in the reference
- [ ] Follow-up (pre-existing, wrong answer): PossibleZeroQ[D[F[x+1],x] - Cosh[x+1] Cosh[2x+2] + 10^-2] is True (reference False; F the Weierstrass antiderivative of Cosh[x] Cosh[2x]) -- every sample point lands at large |x|, where the operand scale (~10^40) hides the constant
- [x] v0.592 per-dir FeynCalc run: 12248/13412 (91.3%; Lorentz 877 -> 1738 after the TimeConstrained fix); baseline rewritten from it (per-dir mode)
- [ ] Follow-up: 32 ids pass per-file but fail per-dir (state left by earlier tests; reference passes them per-dir) -- mostly DiracTrick*FreeIndices-ID8, GluonVertex-ID1, FCFeynmanPrepare-ID51/53 (list: scratchpad fc_lost_v592.txt)
- [x] v0.593 PossibleZeroQ exact-point ladder; v0.594 Times numeric-base power merge; v0.595 assumption-rule pattern capture (Refine[1/Sqrt[r^2], r > 0] was -2)
- [x] v0.596 PossibleZeroQ climbs every rung on exact huge-scale points; v0.597 canonical order (O1) + Solve/SolveAlways ordering + Meijer-G convolution side + Simplify power-distribution polish
- [ ] O2 power normal forms (prototype in scratchpad o1fix: power.c numeric-factor extraction for any non-integer exponent, (1/d)^e -> d^-e; times.c rational-coefficient absorption 12 2^n -> 3 2^(2+n)). All match the reference, but they break recognisers that read the old forms: Simplify half-angle on Sqrt[(1 - Cos[x])/2] (now Sqrt[2 - 2 Cos[x]]/2), infinite Product families on (1/3)^(2^k), Gamma duplication Simplify, a Mellin Bessel integral, Goursat/Residue integrals. Needs those recognisers updated with it
- [ ] Follow-up: the symbolic-n Struve ODE identity takes ~22 s (1.2 s before the canonical order) -- the special-function engine families churn Factor/Together over an expansion
- [ ] Follow-up: numeric_sign (simp_assume.c) reads only Integer/BigInt/Real, so x > 1/2 does not imply x > 0 in fact_implies_strict_positive
- [ ] Follow-up: Sqrt[(2 I) x] -> Sqrt[2] Sqrt[I x] in the reference (complex coefficient)
- [x] v0.597 per-dir FeynCalc run: 12644/13412 (94.3%); 405 gained, 9 lost (DiracOrder-ID54 is dummy-index relabelling of an equal answer; FCFeynmanParametrize-ID28..30 and FCToTeXPreviewTermOrder-ID3 need the Times-level power split below; TID-ID42/44/65 and SetMandelstam-ID7 not yet traced)
- [x] v0.598 Multinomial + Binomial negative/half-integer closed forms (PaVeUVPart 137/139); v0.599 FormatValues (SharedObjectsUpValues 92/97); v0.600 Return from a definition (13 FCLoopBasis aborts); v0.6001 linear box syntax (48 ToExpression::sntx)
- [x] v0.6002 Infinity ordering, v0.6003 PolynomialGCD/Cancel over compound variables (x[i], Pair[..]), v0.6004 NValues + N[x, {p, a}] + N not Listable
- [x] v0.6004 per-dir FeynCalc run: 12951/13412 (96.6%); 317 gained, 10 lost vs v0.597: 6 FCLoopIntegralToGraph (per-dir state; per-file v0.6004 fails 8 where v0.597 fails 12), 4 timeouts under A/B load (DiracTrace-ID29, TdecGrc-ID3, TID-ID13/14 -- being timed)
- [x] v0.6005 O3 power-of-product split + Mellin fullsimp2 shifts only partnered Gammas
- [ ] v0.6006 exponent generators (Variables/Factor/FactorList over b^t, expsplit.c), Simplify exponent/argument normal form + cross-term coprime basis, O4 Times coprime basis for numeric powers -- combined full A/B running
- [ ] v0.6009 number atoms (rules/Cases/Count/Position/DeleteCases never enter Rational/Complex; FreeQ/MemberQ see their head) -- A/B running; v0.6010 DownValue order ignores conditions (FromGFAD 28), v0.6011 OptionsPattern in any position (SUNSimplify 10), v0.6012 SyntacticNegativeQ sums/complexes (SUNSimplify 2) -- written, A/B next
- [ ] Matcher: in a Flat+Orderless head, rest_ s[a_] binds the specific pattern to the EARLIEST factors in the reference (Replace[s[1] s[2] s[3], rest_ s[a_] :> {rest, a}] is {s[2] s[3], 1}; here {s[1] s[2], 3}) -- SUNSimplify ID83-86
- [x] DownValue order: a later repeated-name pattern p[a_, a_] goes ahead of p[a1_, b1_] defined earlier, as in the reference (v0.6022, generality order)
- [ ] Simplify[(18 - 6 n^2 + n^4)/(96 n^2)] keeps the input in the reference (here the expanded 1/96 (-6 + 18/n^2 + n^2)) -- SUNSimplify ID23
- [ ] Risch real-trig reconstruction (rt_realify): 1/(3 + 5 Cos[x]) (real zeros) comes back as complex-argument logs; the test's FreeQ[g, Complex] was vacuous until v0.6009
- [x] v0.6013 D of a compound head + Factor num/den via FLINT; v0.6014 ReleaseHold in heads; v0.6015 ToExpression non-string; v0.6016 Times O4 loop fix + merged-exponent sign (last term, complex) + numeric opposite exponents; v0.6017 Together/Cancel indexed variables (29 s -> 0.02 s); v0.6018 Factor Gaussian content (DiracTrace 53/61); v0.6019 contagion only numeric summands; v0.6020 pattern-headed call single operand in Flat -- all pushed 2026-10-26; FeynCalc per-dir measure pending
- [x] v0.6020 per-dir FeynCalc run: 13132/13412 (97.9%); 165 gained, 12 lost -- 9 FCFeynmanPrepare (v0.6009 FreeQ-on-Rational let Factor2 send 2 - D/2 inside Gamma to Together, which rewrote kernel arguments: fixed v0.6021, Together kernels opaque as in the reference), DiracTrickInsideDiracTrace-ID17/29 (v0.6010 exposed score-based DownValue order: rule order by pattern generality, v0.6022), FCFeynmanFindDivergences-ID24 timeout (not yet traced)
- [x] Perf: memoised definitions were quadratic (f[n_] := f[n] = n over 20000 values ~38 s); per-symbol hash index of the pattern-free prefix -> 0.024 s ; v0.6023 (targeted rule suites + reference diff of Unset/Clear/Block/DownValues=/conditional literals; full-suite A/B still to run)
- [ ] v0.6022 per-dir FeynCalc run in progress (scratchpad fc6022): Dirac 1881 (+7), Shared 4621 (+5), SUN 162 (+2), Pauli 225 (+1) so far; then --update-baseline (local)
- [ ] FCFeynmanFindDivergences-ID24: 15 s alone on v0.6008 and v0.6022 (passes); 120 s TIMEOUT only in the per-dir run -- per-dir state or load, not a kernel regression
- [ ] DownValue redefinition: the reference also replaces equivalent-but-not-alpha-equal patterns (x_ then _ ; x_h then h[___]; x:(_Integer|_Real) then x:(_Real|_Integer)) -- one rule there, two here
- [ ] Apart: splits over a linear factor with radical or I constants only when they are symbolic -- Apart[1/((x - Sqrt[2])(x - Sqrt[3])), x], Apart[1/((x - (-1)^(1/3))(x + (-1)^(1/3))), x], Apart[1/((-i Sqrt[3] + x)(i Sqrt[3] + x)), x] are recombined here, split in the reference; Apart[g[x]/((x - 1)(x + 1)), x] (non-polynomial numerator) declines here; Apart[(z^2 - 1)/z, y] (variable absent) splits here, the reference returns the factored Together -- ToFCPartialFractionForm 6
- [ ] Solve[1 + z^2 + z^4 == 0, z] gives nested Sqrt[1/2 (-1 - I Sqrt[3])] here, (-1)^(1/3)-style roots in the reference; Roots[...] unevaluated here
- [ ] (2026-10-26 finding) the reference's multivariate factor sign is NOT a monomial order: 2-variable cases are lex (x > y), but b - a c / a - b c / a b - c and b c - a d all keep the term without the alphabetically largest variable positive, and no lex/grlex/grevlex permutation or numeric-leading-coefficient heuristic beats plain lex on 559 random factors (493/559) -- an artifact of its factoring algorithm; deprioritised (3 DiracTrace tests). Unit content does differ simply: Factor[4 I a - 4 I b] is (4 I) (a - b), Factor[-I a + I b] is -I (a - b)
- [ ] Factor over Z[i] when the input has complex coefficients: Factor[I x^2 + I] is (1 + I x) (I + x) in the reference (I (1 + x^2) here); unit choice for general complex content ((-4 + 2 I) a + (6 - 2 I) b is (2 I) ((1 + 2 I) a - (1 + 3 I) b) there); Factor[(I x + I)^2] gives -(-1 - x)^2 (pre-existing); Factor of a fraction with Gaussian content (num factored internally, not via builtin)
- [ ] Simplify's RadicalCanon re-dispatch (simp_search.c ~1308, `<=` gate) recurses without bound whenever radical_canon and Times disagree on a canonical form (M11338 stack overflow, fixed at the Times side in v0.6016) -- consider a cycle guard
- [ ] Plus/Times: none open from contagion; Flat ReplaceList singleton wraps (fl[a]) still differ (documented)
- [ ] Simplify tie: (-3 + d)(-2 + d) and 6 - 5 d + d^2 both score 9; update_best keeps the first (strict <); the reference returns the factored one (LeafCount 7 vs 8?) -- unverified tiebreak, wide blast radius (DiracTrace ID71)
- [ ] Factor sign/unit convention: Factor[8 b c - 8 a d] is -8 (-b c + a d) here, 8 (b c - a d) in the reference (FactorList already agrees); I-content not pulled: Factor[4 I a - 4 I b] is (4 I) (a - b) there -- DiracTrace ID45/53/61
- [ ] Factor with Gaussian-integer coefficients is very slow multivariate (18 vars: 8 s vs 0 s) -- DiracTrace ID46/29 timeouts
- [ ] (f -> Times sub-product part fixed v0.6020; remaining: the reference enumerates subject SUBSETS in order and assigns pattern elements within each, Mathilda is pattern-element-major, so q[x_, z_] orientation is retried per f there, not here) Matcher: an UpValue on a Times pattern q[z_, x_] f_[y__] (q Orderless) binds f_ to a sub-product of the Flat Times and tries orientations in a different order (q[a, b] e[a] g[b]: e[a] r[b, g] here, g[b] r[a, e] there); condition evaluations 2/16/48/320 for n = 1/2/3/5 vs 1/4/9/25, plus a second full pass -- DiracTrace ID70 and ID29 (PairContract)
- [ ] Together of a sum with kernel factors does not combine: Together[f[a] (-p - q) + f[a] (p + q)] is 0 in the reference (unchanged here; with a symbol it works); the symbol path in turn expands a single product (Together[x (y + 1)] is x + x y here, x (1 + y) there) -- see feedback_together_no_expand: wide blast radius -- DiracTrace ID61#2
- [ ] Simplify should prefer the factored form: Simplify[(2 - d)(3 - d)] is (-3 + d)(-2 + d) in the reference (6 - 5 d + d^2 here) -- DiracTrace ID71
- [ ] AbsoluteTime[] has 1 s resolution; Unique[{"a","b","c"}] gives all three the same number
- [ ] Factor of a large rational expression is slow (FactorList2-ID10: Factor[q] 51 s while Together 1 s + numerator/denominator factoring 0.4 s): the classical exact_poly_div path in builtin_factor's rational branch; FactorList2 ID5/ID10 time out
- [ ] Coefficient[x^(1+e) + 3 x^(2+e), x] is 0 in the reference (x^e here)
- [ ] FactorList order with a radical generator: {Sqrt[x+y], 1} before {(x+y)^e, 1} in the reference
- [x] O3 Times-level power split (v0.6005), measured against the reference: in a product, Power[Times[c, rest], e] with c a positive number splits into c^e rest^e (y (2x)^b is 2^b x^b y; Pi^a (2 Pi)^b is 2^b Pi^(a+b); (-2x)^b x^a is 2^b (-x)^b x^a), while a lone (2x)^b stays. Needed by FCFeynmanParametrize (Pi^(D/2) (2 Pi)^-D) and FCFeynmanFindDivergences
- [x] Variables/Factor/FactorList split b^(n + k e) into b^n (b^e)^k (FactorList[(x+y)^(-3+3e)] is {{1,1},{(x+y)^e,3},{x+y,-3}} in the reference) -- FactorList2 ID7/8/11, FCFeynmanFindDivergences
- [x] Simplify[a^(3(-1+e)) - a^(-3+3e)] is 0 in the reference (exponent normal form); Simplify[la^2 (la^2)^(e-1), la > 0] leaves la^(2 + 2(-1+e)) (assumption power rule result not re-simplified) -- FactorList2 aborts, FCFeynmanProjectiveQ
- [ ] Together does not pull out integer content: Together[-2 a x6 + 2 b x8] is -2 (a x6 - b x8) in the reference
- [ ] Indeterminate < 1 is False here (IEEE-unordered, deliberate) but unevaluated in the reference
- [ ] Parser: Hold[_Symbol - 1] keeps Times[-1, 1] (the reference folds the literal to -1)
- [ ] P4 acceptance loop: fix largest root-cause groups in the kernel, ratchet

# SparseArray through the functional and procedural builtins (2026-10-24)

Plan: ~/.claude/plans/let-s-continue-our-implementation-clever-frog.md. Spec: docs/spec/builtins/data-structures.md ("Functional and procedural heads").

- [x] Reference ground truth (wolframscript) for ~120 functional/procedural call shapes
- [x] W1 level specs: native Map (leaf-level O(nnz), shape-preserving resparse), MapIndexed/Apply/Scan with a level spec (src/sparse/sparse_func.c)
- [x] W2 iterators: Table/Do/Sum/Product over {i, s} (iter.c, one fix point)
- [x] W3 ordering/set/fold heads answered on Normal (Sort/SortBy kept sparse; Fold keeps a sparse initial value); atom ::normal for Sort/SortBy/Union/Intersection/Complement/Split/DeleteDuplicates (builtin_normal_error)
- [x] W4 AppendTo/PrependTo on sparse; s[[All,k]] = sparse; shape-breaking assignment leaves a List
- [x] W5 Thread over sparse (incl. Thread[s]); Flatten DEEP; Outer sparse only for Times/one-arg; Times with dense arrays sparse; lower-rank sparse broadcast (m + v)
- [x] W6 Clip/Chop element-wise; resparse background = commonest element when the leading one vanished
- [x] listable_sparse: densify cap + Thread::tdlen settle (Range[0] bigv no longer allocates 10^9)
- [x] Dense fixes found: Map/Apply/Scan atomic Rational/Complex; Map All; packed w[[All]] = 0
- [x] tools/sparse_head_sweep.py (sparse vs dense vs reference, 958 heads x 10 shapes); fuzzer func/proc families
- [x] tests/test_sparse_func.c
- [ ] Follow-up (pre-existing, dense): Order/Sort compare Lists from the LAST element (Plus/Times canonical order) -- Sort[{{0,x},{1,0}}] gives {{1,0},{0,x}}; reference {{0,x},{1,0}}. Core expr_compare change, large blast radius.
- [ ] Follow-up (pre-existing, dense): ~700 dense-side differences in the head sweep (DENSE class), e.g. Floor[0, 0] -> 0 (ref Indeterminate), AnyTrue with a non-Boolean test stays unevaluated (ref builds Or), Thread with unequal lengths gives no Thread::tdlen. Re-run: python3 tools/sparse_head_sweep.py
- [ ] Follow-up: Map[f, 1/2, {0, Infinity}] returns 1/2 (ref f[1/2])
- [ ] Follow-up: First[x, s] / Last[x, s] with a sparse default densify the default (head only)
- [ ] Follow-up: Table[i, {i, v}] is a List; the reference re-sparsifies a one-dimensional Table (documented)

# SparseArray stress test, fixes, and beating scipy.sparse (2026-10-24)

Plan: ~/.claude/plans/let-s-thoroughly-stress-test-indexed-hopcroft.md.

- [x] Phase 0: head sweep (1247 heads x 22 call shapes) -> gate modes; `tools/sparse_stress.py` differential fuzzer
- [x] Phase 1: transparency gate (`src/sparse/sparse_gate.c`, `SymbolDef.sparse_mode`, eval pre/post hooks, 2^27 cap + SparseArray::dense, MATHILDA_SPARSE_DIAG=gate)
- [x] Fuzz-found fixes: packed 0^0, `{0.,1.}^0` -> 1, `2.5^0` -> 1., -0.0 printing, symmetric Eigenvalues tie order, linalg FullForm messages, double message on declining builtins (evaluator settled step)
- [x] Full suite A/B vs HEAD worktree (core evaluator change) before push -- clean after fixing the settled-step rule (pointer snapshot) and the eigen test; pushed v0.574-v0.581
- [x] Phase 2a: native reductions (v0.577), structural ops (v0.578), Dot/SpGEMM/MatrixPower/Inner (v0.579)
- [ ] Phase 2b: sparse LinearSolve direct+Krylov, Eigenvalues[s, k] Lanczos/Arnoldi (worker running)
- [x] Phase 3: benchmark 120 broadened, 3-way, every row <= 1.0x
- [x] Phase 4: docs, valgrind on the fuzz corpus, `make check-sparse`
- [x] `x = rhs` re-evaluated its value after the assignment (double messages, Quiet leak) -- v0.581
- [x] Fuzz/worker-found fixes: constructor NULL-side crash (v0.580), Unitize (v0.582), dense KroneckerProduct/triangularize/Transpose/Reverse/IdentityMatrix/Flatten (v0.583), MatrixRank generic rank (v0.575)
- [ ] Follow-up (pre-existing): `Eigensystem` does not exist
- [ ] Follow-up (pre-existing): non-symmetric machine Eigenvalues tie order: {{1.,2.},{0.,-1.}} -> {1.,-1.}, expected {-1.,1.}
- [ ] Follow-up (pre-existing): `ReplaceAll[s, 1]` (a non-rule) returns s; it should stay unevaluated
- [x] `MatrixRank` of a 5x5 mixing machine reals, a symbol and 25-digit integers ran > 30 s -- v0.575
- [ ] Follow-up: `a = Range[6]; Dot[a, {1,2}]` prints Dot::dotsh twice (builtin declines a packed arg -> post-gate unpacks -> re-run)
- [ ] Follow-up: `Take[{1,...,6}, 10]` emits no Take::take
- [ ] Follow-up: dense exact matrix 2-norm `Norm[{{1,0,0},{0,0,2},{0,-1,4}}]` unevaluated
- [ ] Follow-up: `nd_parallel_for` spawns threads per call (no pool); limits small-op speed (Max, A.M10)

# SparseArray (2026-10-23)

Plan: ~/.claude/plans/pasted-content-id-bdcb-let-s-plan-smooth-shore.md. Spec: docs/spec/builtins/data-structures.md.

- [x] Semantics probes (canonical form, raw-object matching, construction, merge rule, Band, Part, properties, messages)
- [x] EXPR_SPARSE node type (src/sparse/): payload, shared pattern, canonical kinds; expr/eval/match/print/sort/precision plumbing
- [x] Constructor (rules, {pos}->{vals}, patterns, Band incl. blocks, dense/packed, existing arrays, standard form) + messages
- [x] COO -> CSR: composite-key LSD radix (12-bit digits), first-wins dedup, background drop; packed-rule direct keys
- [x] Normal (packed when one machine type), Length/Dimensions/ArrayDepth/ArrayQ/VectorQ/MatrixQ, Part read + assign, properties, ArrayRules
- [x] Listable threading (union rule, Times intersection), typed Plus/Times/Power incl. fused merges, ND-kernel reuse, generic tier, N
- [x] Tests: tests/test_sparsearray.c (constructors, messages, raw object, structure, Part, arithmetic, functions, fast-path cross-checks); valgrind clean (startup baseline only)
- [x] Audits: check-c99, check-messages, check-packed-aware, check-compile-coverage, check-nd-surfaces, check-array-exactness
- [x] Docs: data-structures.md, changelog v0.572, docstrings (SparseArray, ArrayRules, ArrayQ, ArrayDepth, Band, Normal)
- [x] benchmarks/120-sparse-arrays vs scipy.sparse: 13 cases, all at parity or ahead (v0.573)
- [ ] Follow-up session: linear algebra (Dot/SpMV/SpGEMM, Transpose, Total, LinearSolve, Det, Inverse, eigen), Map/Flatten, graph heads returning SparseArray
- [ ] Follow-up (pre-existing, not sparse): Sqrt[-4.] gives 1.22e-16 + 2. I (scalar and packed); the exact answer is 0. + 2. I
- [ ] Follow-up (pre-existing): standalone `r = pos -> vals` unpacks both sides (Rule is not packed-aware by the no-nesting invariant)

## Review
- Element-wise results equal the operation on Normal[...] element by element (no whole-operand Real coercion) -- documented in data-structures.md.
- Performance at or ahead of scipy.sparse on every measured op (build 40 vs 41 ms; A+B 5.8 vs 10; A*B 3.0 vs 7.2; Sin 2.8 vs 16).
- Pre-existing failures seen in neighbouring suites (packed_list ToNDArray mixed, numeric N[E^(I Pi/4)-(-1)^(1/4),32], series Integrate[Series]) reproduce identically on a HEAD build.

# Special-function Simplify engine (2026-10-22)

Plan: ~/.claude/plans/similar-to-our-simp-bessel-merry-pudding.md. Derivations: docs/design/simp_special_functions.md.

- [x] W0 engine (`simp_sf_engine.{c,h}`) + Bessel port; Casoratians, K evenness, integer reflection
- [x] W1 Gamma / incomplete Gamma / LogGamma / BarnesG / Pochhammer / Beta / Binomial / Factorial; reflection, multiplication
- [x] W2 PolyGamma / HarmonicNumber / HurwitzZeta / Zeta[s,a] / LerchPhi / Riemann FE / PolyLog
- [x] W3 Erf family, InverseErf, ExpIntegralE, LogIntegral/Ei, Si/Ci/Shi/Chi, Fresnel
- [x] W4 orthogonal polynomials, Airy, StruveH, Whittaker, Fibonacci/LucasL
- [x] W5 hypergeometric (PFQ canonical order, contiguous lattices, Kummer/Euler)
- [x] W6 elliptic K/E (Legendre relation), ProductLog, QPochhammer
- [ ] Follow-up: N[LaguerreL[nu, -1, x]] stays unevaluated (numeric generalized Laguerre at a = -1)
- [ ] Follow-up: Simplify bottom-up spends minutes in TrigReduce on `E^-w (poly in w^(2a+j))` (no special function involved); see test_simp_sf_gamma.c GammaIncomplete note

# Group F crypto benchmarks (2026-10-21)

Plan: ~/.claude/plans/let-s-create-20-additional-quiet-clover.md. Roadmap: benchmarks/CRYPTO_GAPS.md.

- [x] Harness: PARI/GP system in run_all.py, 3-digit experiments, `--only` ranges, harness.gp, crypto_data.{m,py,gp}
- [x] 20 experiments 100-119 (.m/.py/.gp + README each), labels and checks agree across 4 systems except real Mathilda bugs
- [x] Full four-system run; CRYPTO_GAPS.md ranked roadmap; README / requirements / changelog
- [ ] NEXT (from CRYPTO_GAPS.md, in order):
  - [ ] C1 Return inside While/For exits only the loop
  - [ ] C2 AppendTo/PrependTo no-op on packed lists
  - [ ] C3 MapThread unevaluated on substituted packed arrays
  - [ ] C4 Partition[l,n,d,kL,{}] unevaluated
  - [ ] C5 CoefficientList[p,x,n]
  - [ ] C6 Quiet leaks Inverse::method / Thread::tdlen (stdout)
  - [ ] C7 Module temporaries never removed (leak + progressive slowdown)
  - [ ] C8/P3 MultiplicativeOrder discrete log: Pohlig-Hellman + BSGS/rho, no cap
  - [ ] A1 Bit* family (ND + Compile surfaces) — [x] BitXor v0.508 (all surfaces, bignums, ::int); [x] BitAnd v0.510 (all surfaces, bignums, WL-verified simplification, no message); [x] BitOr v0.511; [x] BitNot v0.512 (all surfaces incl. autocompile, bignums, involution, ::argx; NumPy-level); BitShift* open; A2 Hash SHA-2/MD5; A3 Modulus-> linear algebra
  - [ ] P1 integer ListConvolve; P4 packing through Quotient/Map/Dot; P2 Association insertion
  - [ ] P5 fp-LLL; P6 machine-int Sqrt; P8 Times product tree; P9 InterpolatingPolynomial Modulus; P10 PrimitiveRoot; P11 PolynomialRemainder x^n+1

## Review
Results: see benchmarks/CRYPTO_GAPS.md headline. All headline bugs re-verified by the lead on the current binary; the 110 Fermat root cause was corrected (machine-int `Sqrt`, not bignum sqrt).

# Kernel fixes from the book pass (2026-10-20)

Plan: ~/.claude/plans/let-s-update-the-mathilda-cryptic-bee.md (W1-W7). Parallel worktree workers; lead integrates serially with version bumps v0.482+.

- [x] W1 Integrate: spurious Infinity::indet (Check), Exp[-xt]/t^2 hang, zeta(3), PV symbolic, PV Log[b/a], E1 family
- [x] W2 MeijerG/PolyLog reductions (Erf, BesselK, Pi/2, Pi/4, Catalan, -7 zeta(3)/16)
- [x] W3 DSolve vpS leak + answer simplification; Limit DirectedInfinity
- [x] W4 PolyLog[0,2,2.] real; D StruveH; D PolyLog[n,p,z]; StruveH half-integer; HypergeometricU[-n,..]; DirichletL exact Interval
- [x] W5 Minimize: TimeConstraint overrun + separable const factor; simplified optima; MZ_MAX_INEQ cap; open-boundary pole; slow LPs; docstring
- [x] W6 StringCases $n; ToCharacterCode enc; IntegerString Roman; TakeLargest ties; Definition ^=; Dot printing; ::tagpos; Plus/Times honour cleared Orderless
- [x] W7 Compile: Boole; exact Chop tolerance
- [x] integrate serially (v0.482-v0.507, tagged), full-suite A/B vs fe2fcb54: 35 failing suites identical to baseline (same FAIL lines)
- [x] book follow-through (a4bb2d19; 564 pp, check-links OK)

# Book update v0.290 -> v0.480 (2026-10-20)

Plan: ~/.claude/plans/let-s-update-the-mathilda-cryptic-bee.md. Backlog + status: book/BOOK_UPDATE_REVIEW.md.

- [x] Step 0 backlog (BOOK_UPDATE_REVIEW.md)
- [x] Wave 1 REVIEW fixes R1-R5, R7, R8, R10 (R6 -> A, R9 -> B)
- [ ] Wave 2/3 writers A-G (parallel, disjoint chapters)
- [ ] spurious Integrate::nonelem kernel fix (worktree agent)
- [ ] site index regen, check-links, usage, pdf, index terms, changelog, commit

# RandomPrime (v0.468, 2026-10-19)

Plan: ~/.claude/plans/pasted-content-id-4ce0-let-s-implement-steady-widget.md

- [x] shared PrimeQ test mth_is_prime_u64/_mpz (facint.c); PrimeQ routed through it
- [x] RandomPrime in random.c (table / u64 rejection / mpz rejection + existence scan), packed output
- [x] SYM_RandomPrime, Protected, docstring, SKIP_DIMS entry
- [x] tests (test_random.c, 10 cases incl. primality cross-check)
- [x] docs (random-number-generation.md, changelog), version bump
- [x] valgrind (per-call clean), check-c99/messages/packed-aware, PrimeQ test binaries (primenu stale expectation is pre-existing)

# Mathar integral corpus + Integrate extensions (campaign, 2026-10-18)

Plan: ~/.claude/plans/i-would-like-to-cozy-swan.md.  Source: arXiv:1207.5845 TeX
(scratchpad, sha256 in corpus header).  Tooling: tools/mathar/ (extract.py,
tex2m.py, verify.wls [Mathematica oracle], instance.wls, build_corpus.py,
check_override.py, overrides.json).

- [x] TeX->InputForm translator + extractor (1007 integral sites; 593 auto-translated)
- [ ] oracle verification of auto translations
- [ ] hand repair (sharded agents) of SKIP-PARSE / oracle-rejected entries -> overrides.json
- [ ] corpus files + runner test_mathar_corpus.c (S/N modes, parallel pool, JSON) + CMake
- [ ] baseline run; fix every WRONG / CRASH first
- [ ] triage doc docs/design/mathar_integrate_triage.md (classes ranked)
- [ ] extension stages, one per class (commit + version + tag each)
- [ ] backlog of remaining classes

# BlakeRationalBaseDescent rebuild (v0.456)

Plan: ~/.claude/plans/in-factorisation-temp-we-have-velvety-phoenix.md.
Sources: factorisation_temp/rational_base_descent_revised.tex, lattice_rbd.tex.
(v0.455 was taken by a concurrent strings commit.)

- [x] fi_rbd.h core API; fi_rbd_descent.c (Classic, Exact scaled + jump + batched gcd, AllHits, multiplier)
- [x] fi_rbd_bases.c (Stern-Brocot BFS, Sum order, perfect-power filter, simplest rational)
- [x] fi_rbd.c glue + hit cache; FiRbdOpts in FiCtx; suboptions + alias heads in fi_builtin.c
- [x] threaded deterministic base search (FiClaim cap, lowest index wins)
- [x] fi_rbd_lll.c (native integral LLL; FLINT fmpz_lll dispatch)
- [x] fi_rbd_lattice.c (HG detector, square-free part + p-adic integer roots, (t,d) selection); Lattice/TwoPass/Coppersmith
- [x] tests (paper examples, comb, multiplier, lattice 197-bit, edge cases, docstrings)
- [x] verify_methods.py --rbd-planted (975 calls, 0 wrong); perf old vs new; leaks 0; no-FLINT compile
- [x] extensive parent docstring (user request), docs, changelog, version 0.456

## Review (v0.456)
- All the papers' claims reproduced (independent Python reference): Ex.1 (512, -2/0), 2^1041+1 four hits,
  R_2224 14 hits, (153^153+1)/154 7 hits, comb sweep 533 bases -> 22/7 and 11/7 only.
- Exact kernel 37-100x faster per base than v0.454 (single thread); threads on top.
- The paper's 2048-bit challenge modulus factored with no base given: 106 s wall, 16 threads.
- Bugs found on the way: HG rows not square-free (p-adic finder needs h/gcd(h,h'));
  lattice regions too coarse for TimeConstrained; cofactor fallback cost on AllHits leftovers;
  verify generator looped forever when (a/b)^k/q was too small to hold a prime.
- Open: native LLL slow (0.2-0.7 s per call at 197 bits vs ms with FLINT).

# DirichletCharacter + DirichletL (v0.450)

Plan: ~/.claude/plans/pasted-content-id-6d9a-let-s-implement-stateful-locket.md.
Ground truth (wolframscript 14): DirichletCharacter attrs {Protected} (threads
over lists internally); DirichletL {Listable, NHoldAll, Protected} -- user asked
Listable|NumericFunction|Protected. 2^a (a>=3) digit order: (-1)-digit most
significant, then the 5-digit; prime-power digits smallest prime first. Value =
unit * E^(I Pi r), r in (-1,1] (Mathilda does not canonicalise E^(I Pi r), so the
engine folds). Messages: intp / invl / int. Exact: s<=0 always (B_{n,chi}),
s=1 primitive non-principal; s>=2 only k=1. Mathematica MR ~300-500 us, AP 8 ms.

- [x] character engine `dirichlet.{c,h}` (factor, PH discrete log, conductor, cache)
- [x] DirichletCharacter builtin + messages + list threading + packed path
- [x] DirichletL exact (k=1 Zeta, s<=0 gen. Bernoulli, s=1 primitive)
- [x] machine kernel `sf_machine_dirichlet.c` (E-M with expm1 tail, functional eq.)
- [x] FLINT acb_dirichlet_l bridge; HurwitzZeta template fallback; precision tracking
- [x] N keeps k, j exact (numericalize special case)
- [x] NDArray/packed path, AWARE, REG_N, Compile infer/emit (MeijerG-style)
- [x] Interval (arb ball + derivative-sign certification), real characters
- [x] info.c, sym_names, docs, changelog, version 0.450, audit tool probes
- [x] tests (test_dirichletcharacter.c, test_dirichletl.c) + valgrind
- [x] benchmark 97-special-functions

## Review (v0.450)
- Mathematica parity: 148,138 character values; 1152 exact L-values; all spec examples.
- Machine kernel <= 6e-14 rel (3000 random cases vs arb); five surfaces bit-identical.
- Throughput run caught a silent slow path: complex chi at real s < 1/2 declined in
  sfg_loggamma_c (negative real axis) -> arb fallback, 368 us/call. Fixed (real lgamma
  + sign phase); now 3.5 us.
- valgrind: totals identical for trivial / 1x / 4x workloads (startup baseline only).
- Found, not fixed (pre-existing, core): (1) SameQ of a packed complex array vs its
  evaluated List fails when an element has im == 0 (Complex[x,0.] vs x); (2) a
  message from an unevaluated call inside Quiet re-fires when the enclosing
  expression re-evaluates it (LerchPhi/HurwitzZeta/JacobiSymbol too); (3)
  test_numeric N[E^(I Pi/4)-(-1)^(1/4),32] and a stale AiryBi stress gap fail.

# MeijerG machine kernel for the log case (v0.446)

Goal: `MeijerGlog` (b's an integer apart) ran 119 s per 10^6 buffer / 456 us scalar,
because every point fell to the arb perturbation engine. Replace with an exact
machine residue-series kernel.

Method: G = -sum of residues of F(s) w^s at the poles s = beta + k of each
integer-spaced class of b_1..b_m. Laurent expansion of F at s = beta + eps
(arb, once per plan), then the exact rational step F(s+1) = F(s) R(s) in
double-double to tabulate c[k][j] (the coefficient of w^(beta+k) log^j w). Per
point: ascending sum in double, measured cancellation; re-sum in double-double
when > 6 bits are lost (log w, w carried as dd); arb only past 45 bits / table end.

- [x] `sf_dd.h`: dd + complex dd arithmetic, exp/log/sincos in dd
- [x] `flint_mg_laurent`: Laurent coefficients of prod Gamma(x_i + s_i eps)^(+-1)
- [x] log table build in `sf_mg_plan`; `sf_mg_plan_free`; memo owns tables
- [x] per-point evaluator (real + complex lanes, double then dd)
- [x] scalar path memoises log-case plans; ndarray/flat free correctly
- [x] tests vs mpmath (real, complex, dual p>q, multiplicity 3, r != 1, shifts), valgrind
- [x] surfaces bit-for-bit (scalar / List / packed / NDArray / Compile)
- [x] benchmark re-run, report + tex, docs/spec + changelog, v0.446

## Review
Pushed `bf002df8` (tag v0.446) and `f3c6185b` (benchmark). MeijerGlog 456 -> 2.99 us
scalar, 119 s -> 0.32 s per 10^6 buffer; 36 references <= 4.5e-16. Found on the way:
the dual's `1 - b` rounding was amplified ~100x (fixed in the log table; the non-log
Slater dual still forms it in double).

# Special-Functions Shootout benchmark

Plan: `~/.claude/plans/let-s-write-a-benchmark-optimized-hammock.md`

Self-contained 4-engine benchmark (Mathilda vs Python scipy+mpmath, Maxima, wolframscript)
over machine-real / complex / arbitrary-precision, measuring speed (scalar latency +
machine-real vectorized throughput) and accuracy (cross-engine agreement, no oracle).
Standalone folder `benchmarks/97-special-functions/` (numbered to shelve with the rest, but
skipped by `run_all.py` discovery via its `STANDALONE` set). No version bump.

## Build
- [x] Confirm engines present: Mathilda, venv scipy/mpmath/numpy, Maxima 5.49, wolframscript 14.0
- [x] Probe engine I/O formats (Mathilda InputForm/SetPrecision; Maxima interval/bigfloat/complex)
- [x] Verify scipy/mpmath callable names + sympy availability
- [x] `registry.py` — 46 numeric heads + 7 exact heads, per-engine templates + domains + callables
- [x] `run_shootout.py` — generate `.m`/`.mac`, run 4 engines, parse, agreement+timing → results JSON
- [x] Smoke subset across 4 engines × 3 regimes; fixed 3 parser bugs (WL backtick, dps-before-parse, Maxima complex)
- [x] Full numeric sweep (53 cases); disagreements all real (Maxima branch/symbolic), not parser bugs
- [x] Vectorized machine-real throughput (Mathilda packed vs scipy)
- [x] Exact-arithmetic section (Fibonacci/LucasL/BernoulliB/EulerE/HarmonicNumber/BarnesG/Hyperfactorial)
- [x] `report.py` — results JSON → LaTeX longtable/booktabs fragments + macros
- [x] `special_function_performance.tex` — standalone article; rendered PDF (10 pp)
- [x] `README.md`
- [x] changelog note `docs/spec/changelog/2026-10-12.md`
- [x] Send PDF to user + headline summary

## Review

Delivered `benchmarks/97-special-functions/` (numbered for shelving; `run_all.py` skips it via
its `STANDALONE` set): `registry.py`
(spine), `run_shootout.py` (4-engine driver), `report.py` (JSON→LaTeX), `special_function_performance.tex`
+ rendered PDF, `README.md`, `results/2026-10-17.json`. Contributor-facing tooling, no kernel change,
**no version bump**.

Results (53 numeric heads × 3 regimes × 4 engines):
- **Coverage:** Mathilda 152 head×regime cells = Mathematica 152 = Python 152 (mpmath fallback); Maxima 124
  (lacks HurwitzZeta/PolyLog/HypergeometricU/Whittaker numerics + orthopoly-at-complex).
- **Accuracy (agreement, no oracle):** MR/C ~13–16 digits, AP ~50; exactly **1** genuine disagreement
  (Maxima `expintegral_chi` adds a spurious iπ on the real axis). All 7 exact heads byte-identical.
- **Speed:** scalar latency — Mathilda ~12× (MR) / ~9× (C) slower than SciPy's compiled C per call, but
  **~2× faster in arbitrary precision** (often the fastest engine). Vectorized throughput (10⁶ buffer):
  Mathilda's packed kernels beat SciPy on most heads, up to **209× (StruveH), 136× (BesselY), 46× (BesselJ)**.

Key gotchas fixed: wolframscript `InputForm` backtick precision suffix; parsing CAS AP strings before raising
mpmath dps (truncated 50-digit values to 15); Maxima complex `a*%i+b` / nounform / `%pi` partial-eval; scipy
0-d-ndarray + complex-declining funcs → mpmath fallback; sympy-import charged to first exact timing.

---

# DSolve — the next 500 (§2.2.46–§2.2.50, Problems 4501–5000, M74–M78)

Plan: `~/.claude/plans/let-s-continue-our-implementation-twinkling-reef.md`. Executed as ONE
batch (fixes are shared across sections) in two commits: core CAS fixes (v0.434) + DSolve
batch with the five corpora and gates (v0.435).

- [x] Fetch + convert all five (§2.2.46 has 55 systems); indvar green; spot-audit →
      converter fix `\operatorname{arccot}` → ArcCot (4924, §2.1.2-756)
- [x] Baseline 89/83/76/85/90 = 423/500, 0 FAIL
- [x] General fixes (see DSOLVE_PLAN M74–M78): Together/Cancel binder + Log semantics,
      Factor SIGFPE, ∫Secⁿ, quiet Risch probes, inert integrating factor, Riccati
      particular, ExactODE inert, Kummer U, separable split + branch check, UC screen,
      system trig 2nd pass
- [x] Full per-record A/B vs HEAD (51 sections) → found + fixed 8 regressions incl. 2 FAIL,
      1 wrong-as-UNEVAL, 2 crashes; final: 0 lost, +41 old; new 94/89/85/88/92 = 448/500
- [x] Unit suite: only pre-existing HEAD failures; ratcanon test updated; c99/messages green
- [x] Gates 6/11/16/12/8; reports; STATUS/README/PLAN/changelog/calculus.md/algebra.md
- [x] valgrind on the new paths
- [x] commit + tag v0.434, v0.435

## Review — next 500 (§2.2.46–50)
423 → 448 / 500, 0 FAIL, 0 crash; older sections +41 with zero per-record losses. The
biggest wins were not DSolve methods but core correctness: Together/Cancel were silently
value-changing (binder substitution, Log expansion), Factor could crash the kernel, and
∫Secⁿ hung. Ten older gates are red on HEAD already (drift since M73) — flagged, not
rebaselined.

---

# MeijerG (+ minimal FunctionExpand) — v0.445

Plan: `~/.claude/plans/pasted-content-id-088c-let-s-implement-warm-map.md`.

- [x] Mathematica calibration probes (reduction policy, hdiv, z = 0, Gamma-pair move)
- [x] Machine Slater engine `src/special_functions/sf_machine_meijerg.{c,h}` (plan + eval, arb fallback)
- [x] arb engine in `src/flint_num_bridge.c` (regularized pFq, log case by adaptive perturbation)
- [x] Builtin `src/special_functions/meijer_g.{c,h}`: validation, sort, hdiv, threading, z=0, reductions
- [x] NDArray/packed (AWARE) + ndkernels nary kernel + Compile (cap 8 -> 24, real-arm imag check, VKERNN tile op)
- [x] D (deriv.c), Series (series.c; + Puiseux O-term fix), FunctionExpand
- [x] tests/test_meijerg.c + CMake; valgrind (REPL 1x/4x + test binary == Print[1] baseline; fixed times.c uninit)
- [x] audits (c99, messages, packed-aware, compile-coverage [HEAD_SHAPES], nd-surfaces, fastpath gate)
- [x] benchmark registry + run + report/tex (results/2026-10-17-final-v0445.json)
- [x] docs (special-functions.md, changelog), version 0.445, commit + tag

## Review — MeijerG (v0.445)
MeijerG with exact/symbolic, machine, arb and complex numerics; buffers; Compile at scalar
and rank-1 (new VKERNN tile op); D, Series (log case by exact eps-Laurent), FunctionExpand.
Fastest engine in all 9 shootout cells (mpmath 2-234x, Mathematica 11-670x slower).
Four core bugs surfaced and fixed: Series Puiseux O-term (x^(p/q), q>2), a Times<->Power
radical-fusion cycle ($RecursionLimit), a Times uninitialised read, NumericQ on list args;
plus MPFR 2F1 via arb (60 ms -> <1 ms near |z|=1) and a Compile real-arm wrong answer
(imaginary part dropped). Full ctest: 20 failures, all reproduced on HEAD (per-record A/B:
0 regressions, 11 corpus records U->P).

---

# DSolve — the next 500 (§2.2.51–§2.2.55, Problems 5001–5500, M79–M83)

Plan: `~/.claude/plans/let-s-continue-our-dsolve-snoopy-biscuit.md`. One batch, as M74–M78.

- [x] Fetch + convert all five (all 100 scalar, 0 IVP, 0 systems; Kamke-ordered first-order:
      Abel 2nd type / homogeneous / dAlembert / Clairaut / quadrature-in-y'); indvar green
- [x] Baseline (HEAD v0.445 binary snapshot) → reports
- [x] Triage + general fixes
- [x] Full per-record A/B vs HEAD on all 56 sections; 0 FAIL / 0 crash / 0 lost
- [ ] Unit suites, c99/messages, valgrind
- [x] Gates, reports, STATUS/README/PLAN/changelog/builtins docs
- [ ] Version bump(s), commit, tag, push

## Review — next 500 (§2.2.51–55)

- **Result:** 431 → **462 / 500**, 0 FAIL. Gates 18 / 4 / 5 / 9 / 7 (gap 17 / 4 / 4 / 8 / 5 + a named load margin). Three of HEAD's 431 were
  wrong answers (5005/5007/5008).
- **A/B** vs HEAD v0.449, all 51 older sections, same load: **+22** (passed by neither HEAD
  run). The 4 losses are HEAD wrong answers (2.1.2-777, 2.2.48-4777/4779/4792; residuals
  checked), plus 2 flutterers that pass on rerun. §2.2.48 gate 16 → 20 (+2 for the slow new gains 4774/4727), §2.2.35 2 → 1,
  §2.2.36 7 → 5.
- **The late-slot lesson:** the first full A/B showed 14 real losses. Bernoulli-on-`Expand`
  and Exact-by-μ(u) sat *inside* their early methods and claimed equations the
  specialists closed. Moving both to late slots, plus the linear integrating-factor
  constant drop, cleared all 14.
- **Open:** intermittent SIGILL under load. A TimeConstrained async jump lands inside a
  non-GMP malloc (`symmemo_lookup`, Expr nodes). It is pre-existing and occurs at the
  same rate on HEAD. The fix belongs to a TC design pass (all-cooperative jumps, or
  guarded allocation of Expr nodes).
- **Residue 38:** Abel 2nd type, Riccati/Chini with symbolic exponents, elliptic
  separables, symmetry classes, `y = G(x,y')`, lincoeff `F(L1/L2)`, the `u = E^(2y)`
  substitution.

## Integrate: Bessel hypergeometric / MeijerG stage (v0.544, 2026-10-23)

- [x] Derive and numerically verify D1-D7: series (Chu-Vandermonde 2F3), Sin reflection, term-by-term with Log split, Mellin-Barnes reps (Y, K, KK, IK, JY, J^2+Y^2), recurrence/Wronskian reduction, telescoping for Int D_n/x
- [x] `src/internal/BesselHyper.m` + `try_besselhyper` after Holonomic, `Method -> "BesselHypergeometric"`
- [x] `tests/test_integrate_bessel_hyper.c` (diff-back at 3 points, 1e-20)
- [x] Holonomic / integrate suites; check-c99, check-messages; valgrind (stage pinned: no new leak)
- [x] Docs (calculus.md), changelog, version 0.544

### Review
All 9 originally failing probes now close, plus integer/symbolic Y/K orders.
Boundary (declines): >2 factors, different arguments, mixed ordinary/modified
families, Mellin log-degenerate cases with nothing to telescope.
Pre-existing, not from this change: `integrate_risch_transcendental_tests`
fails on `x*2.71828^(-x)` (closed by ParallelMixedTower); a 64-byte
Module-scoping leak on `Integrate[BesselJ[0,x]^3, x]` in a later cascade stage
(both Bessel stages pinned are clean).

## FeynCalc remaining correctness gaps (2026-11-02)
Plan: packages/feyncalc/FEYNCALC_REMAINING_GAPS.md (195 tests, clusters G1-G13).
- [x] G1 Solve empty system / momentum shifts ; v0.6127
- [x] G6 PaVeReduce ; v0.6128
- [x] G5 GA::noint ; v0.6129
- [x] G4 PowerExpand/FunctionExpand, G9 Series var, G11 GroebnerBasis option ; v0.6130-31
- [x] G2 Factor sign convention, G3 InputForm printer ; v0.6132-33
- [x] G10 FeynRule/FunctionalD ; v0.6134; G8 mostly closed (v0.6136-39)
- [x] v0.6145 round 12: FindDivergences ID2/3 (Simplify numeric-basis pre-pass kept (la^2)^ep abstracted), SetOptions on symbol lists (PaVe BReduce), Together compound-arg atoms (NPointTo4Point), pure-function body sharing (Isolate 0.11x -> 0.52x); 13368, superset
- [ ] G7 Feynman parametrisation -- bisected 2026-11-03 (scratchpad g7a/g7b), causes:
  - [x] F Power: perfect-power integer base under a symbolic exponent (4^(D/2) -> 2^D, 12^(D/2) -> 2^D 3^(D/2), (1/4)^e -> 4^-e) -- Parametrize ID10/11 (power.c) -- v0.6146; ID11 also needed Simplify's exponent-content fold (4^(-2+2e) -> 16^(-1+e)) and D; ID11's prefactor now matches, its remaining diff is B inside the power base
  - [x] C Together splits the integer part of a symbolic exponent on a non-sign-normal base ((b - a)^(-1 + n) -> -(-a + b)^n/(a - b)) -- Parametrize ID26 (rat.c) -- v0.6146, negative integer parts only; (b - a)^(1 + n) -> -((a - b) (-a + b)^n) still open (the product re-merges into (-a + b)^(1 + n))
  - [ ] A Simplify[e, sum == 1]: per-subterm/coefficient reduction, compared before the stronger plain Simplify wins -- Prepare ID11/13/14 (simp_reduce_by_equations)
  - [ ] B nested Collect with simplified coefficients (x1 x2 + ... -> x4 (x3 + x5) + x1 (...) + x2 (...); m + s x - s x^2 -> m - s (-1 + x) x) -- Parametrize ID6/20 (simp_search.c try_collect_per_variable)
  - [ ] H factor a common base with integer-differing exponents (x^(a - 1) + x^a -> x^(-1 + a) (1 + x)), also Together -- Parametrize ID44/10
  - [ ] E fold a monomial into a power of the same product -- Parametrize ID9 (simp_power.c)
  - [x] D Legendre duplication on shifted Gamma ratios over-applied (Simplify[Gamma[-2+2e]/Gamma[-2+e]] stays in the reference) -- Parametrize ID11 -- v0.6146 (simp_sf_engine.c sf_improves: a score rise needs a whole family eliminated)
  - [x] DECIDED (2026-11-03, user): `3e-3` is the Real 0.003 (Mathilda's e-notation extension stays) and `3 e-3` is Plus[Times[3, e], -3], which the parser already does. Write a space when e is a symbol.
  - [ ] NEW: OutputForm prints -x^(-2) as -1/x^2 (reference -x^(-2)); InputForm is right
  - [ ] NEW: a bignum base under a symbolic rational exponent that is not an exact root is not split per prime ((3^50 2)^(x/2); the reference gives 2^(x/2) 847288609443^x)
  - [ ] AddScalingParameter-ID6: Simplify finds a strictly simpler form than the reference (simp_split_multiplicative) -- goes with the tie-breaking item
- [ ] With does not rename a Function's bound variable captured from its value: With[{v = 1 + y}, Function[y, {y, v}]][2] is {2, 3} (reference {2, 1 + y})
- [ ] InputForm of a pure function: the reference prints "a + #1 & " (trailing space)
- [ ] purefunc: application still walks the whole body (~2 ms for a 120k-node bound value vs the reference's 12 us); a cached "contains Slot/names" summary would make it O(1)
- [ ] Simplify tie-breaking (FCDiffEqChangeVariables x3, Factor3-ID10)
- [ ] G12 SU(N) (SUNSimplify ID23/83/84, SharedObjectsBehavior-ID201)
- [ ] G8 leftovers: Collect2-ID30, FCSchoutenBruteForce-ID5
- [ ] G13 singletons (see FEYNCALC_REMAINING_GAPS.md)
- [ ] FortranForm/CForm printer (Write2 ID1-3, 5-7)
- [ ] v0.6144 per-dir corpus + timing refresh; raise BASELINE_PASS.txt

# Repository cleanup + README (2026-11-02, docs only, no bump)

Plan: ~/.claude/plans/snappy-sprouting-pie.md

- [x] Move root plans/notes, plans/, reports/, thoughts/ -> docs/notes/; blogs/ -> docs/blog/; rewrite refs (149 files)
- [x] Untrack generic AI-tool scaffolding + worktree gitlinks; remove dead makefile_tests, run_lldb.sh, load.m, *.bak, repo-map.md
- [x] .gitignore reorganised; local PDFs -> ignored papers/; git status clean
- [x] README rewrite (verified example session), CONTRIBUTING.md, docs/building.md restructure, docs/notes/README.md
- [x] Changelog entry
- [x] Verify: build, check-c99/messages/compile-coverage, link check clean; ctest -LE nightly: all pass except dsolve_tests (EigenvalueProblem y'[0]==0,y[Pi]==0 check) -- pre-existing, the diff changes no code

## SeparablePolynomialDecomposition + Simplify stage (v0.6177, 2026-11-05)
- [x] Package `src/internal/simp/SeparablePolynomialDecomposition.m` (user's code; `EqualTo[0]` → `# === 0 &`, as EqualTo is missing; per-row CoefficientRules for 88× on the flattening; zero/decline/inexact rules)
- [x] Inexact: `Rationalize[p, 0]`, else return p (user's rule)
- [x] Simplify stage `try_separable_decomposition` (simp_search.c), eager load in core_init
- [x] Tuned on a 63-case corpus: 1 orientation, ≤5 vars, no product gate (LeafCount −14%, +22% time)
- [x] tests/test_separable_decomposition.c (10 groups), tests/bench_separable_decomposition.c (nightly; verified to fail on the old code)
- [x] Docs (simplification.md), changelog, v0.6177; check-messages, check-c99, leaks clean
- Review: Rationalize defects (drops 1e-300 x beside 1e300; 30-digit Pi → ~1e-17) and Simplify[Sin[p]] > 60 s on the 251-leaf example are existing issues, recorded as follow-ups.

## v0.6178: Rationalize exact core; SeparablePolynomialDecomposition moved to FullSimplify — review
- [x] Rationalize: every mode in exact GMP arithmetic (tiny/huge/subnormal reals, MPFR precision, bignum tolerances, exact bignums). 4 new test groups in test_rationalize.c.
- [x] Re-measured the Simplify stage: +26% on the 63-case polynomial corpus (interleaved, 3x each). Removed the C stage; simp_search.c is back to v0.6176.
- [x] FullSimplify `Separable` transform, memoised per call: 38 leaves on the example, +45% FullSimplify time on polynomials, no measurable cost elsewhere.
- [x] ctest -LE nightly: 591/593 passed in the loaded run. image_tests and parallelmixedtower_tests hit SIGALRM under machine load (load average ~44); both pass alone, and interleaved old/new image_tests timings show no regression. check-messages, check-c99 and leaks: clean.
- Open: N of a near-midpoint subnormal rational; SetPrecision[x, Infinity] gives a Real; [Full]Simplify[Sin[p]] slow.

## Experimental`FeynCalc`DiracTr (v0.6189) — review

- [x] `src/experimental/feyncalc/diractr.c`: native twin of Rolf Mertig's `diracTr` (Woxi #2142), SameQ to it. No evaluator calls: shared `g` nodes, integer matching rows, a row-moving LSD radix sort (2 digits per pass), a bottom-up stamp with `eval_mark_fixed_point_like`. Repeated arguments merge natively. Rules on `g`, arguments or arithmetic fall back to `Expand[...]`, unstamped.
- [x] `eval.c`: `x = rhs` skips the mention walk when rhs is a compound, still-reusable fixed point. It was about 40% of `r = DiracTr @@ Array[x, 16]`. Diffed against the old binary on the self-referential Set cases: identical.
- [x] Measured at n = 14 on a loaded machine (load average 9-21): C 26-40 ms; `.m` 2.9-3.9 s, 9.0 s in the reference kernel; FORM 0.58 s (per the issue). n = 16: C 0.5-0.7 s. Measured before the radix rewrite: 103 ms (n = 14) and 2.6 s (n = 16).
- [x] `tests/test_experimental_diractr.c` (8 groups) passes. `ctest -LE nightly`: 601/601. valgrind leak summary identical with and without the calls. check-c99, check-messages and check-packed-aware are clean.
- [x] `benchmarks/123-native-vs-m` (group G). Found while building it: a HoldRest `benchIf` given the head name through a variable is silently left unevaluated. Also, parsing a statement interns the symbol, so `Names[]` presence must be decided before the symbol is parsed.
- Open: the remaining C-path cost is one Times node and one args array per term, which is irreducible as a boxed Expr; `Cases[_, _g, Infinity]` + `Union` on the result costs 3-5× the build.

## Dense linear algebra: remaining slow cases vs scipy (v0.6221)

Source: the open items of the sparse linear algebra review (complex Cholesky 76x, MatrixFunction[Cos] 23x, Hermitian Eigensystem 20x, exact CharacteristicPolynomial 29x, Adjugate 13x). Re-measured first; each gap traced to a root cause before any change.

- [x] Complex Cholesky: ~95% of the time was boxing the factor into Complex[...] nodes (`na_finish`, a pre-v0.402 restriction). Complex results stay packed now. 0.10 → 0.016 s (scipy 0.006).
  - [x] Found while doing it: packed complex vs boxed SameQ was False when an element has a zero imaginary part. SameQ/UnsameQ were not packed-aware, so the gate materialised Complex[1.,0.]. Put them on AWARE; expr_eq and the hash treat a zero-imaginary element as Real. A first attempt that changed ndarray_buffer_element_to_expr broke packed-complex display (`2. + 0. I`) and was reverted.
  - [x] Found while doing it: `(I/2) * packed` stayed unevaluated (scalar_value rejected Complex with Rational parts).
- [x] MatrixFunction[Cos] 100x100: actually a WRONG ANSWER, unevaluated (benchmark was timing the failure). Higham–Davies truncation bound + unbounded incremental derivative cache. 0.015 s, err ~1e-15.
- [x] Hermitian eigen: packed path used general zgeev (slow, complex eigenvalues with roundoff imaginary parts). zheevd + O(n^2) self-check on packed and boxed paths. Eigenvalues 0.086 → 0.011 s (numpy 0.015); Eigenvectors 0.11 → 0.038 s (numpy 0.042).
- [x] Adjugate: LU det*inv when rcond >= sqrt(u), SVD kept for near singular. 0.0185 → 0.0017 s (numpy 0.0026).
- [x] CharacteristicPolynomial all-rational: FLINT fmpq_mat_charpoly. 40x40: 1.25 → 0.002 s (sympy 0.22).
- [x] Tests in test_packed_list, test_matfunc, test_eigensystem, test_minors_adjugate, test_characteristicpolynomial, test_cholesky.
- Open: CharacteristicPolynomial[m, non-symbol] evaluates where the reference gives General::ivar (pre-existing). Complex Cholesky still 2.7x scipy (load + Hermitian check + copy).

## REPL modernisation PR 1: Ctrl-C to $Aborted, persistent history, Tab completion, colour (started 2026-11-11)

Plan: thoughts/shared/plans/2026-11-11-repl-modernize-pr1.md. Research: thoughts/shared/research/2026-11-11-repl-modernize-pr1.md.
Branch feat/repl-modernize (worktree mathilda-repl). Rules for this PR:
- No version bump, and no version in commit titles. Versions are assigned at rebase.
- Shared files get append-only edits: one appended block in tests/CMakeLists.txt, its own REPL changelog heading, no sym_names edits.
- In core.c, only tc_deadline_passed is touched.
- The src/term/term_interrupt.h API (mth_interrupt_pending / mth_interrupt_request) is fixed for other branches.

- [x] Phase 0: baseline worktree /tmp/mathilda-pr1-base (7e7bc9fb) built; tests/pty/repl_pty_test.py; goldens recorded from baseline; appended CMake block with repl_pty_test (skip 77); harness_can_fail seen failing
- [x] Phase 1: makefile SRC += src/term, LIB_OBJ filters term_readline.o; term_lex (mth_input_complete moved, lexer context); term_lex_tests; nm libmathilda.a has no rl_ refs
- [x] Phase 2: term_interrupt.{c,h} flag API (§4.1); eval poll (loop + stamp fast path); CheckAbort clears; AbortProtect honours; top-level clear; tc_deadline_passed interrupt-aware after the 44-site audit (A/B table in commit body); message gate; Pause sliced; Raylib loops; interrupt_tests (13 cases); kernel suites; perf gate ≤ +1% or noise floor
- [x] Phase 3: term_interrupt handler (SA_RESTART, 3 states, double Ctrl-C within 1 s gives _Exit(130)); term_input seam + stdio backend; term_readline (GNU signal hook, libedit degraded); repl.c single loop and Dialog reader; banner; term_interrupt_tests; pty ctrlc_* cases; USE_READLINE=0 builds; manual libedit check
- [x] Phase 4: term_history (own escaped format, 0600, truncate at load, MATHILDA_HISTFILE / MATHILDA_HISTSIZE); readline feed; Dialog entries; term_history_tests; pty history_* cases
- [x] Phase 5: names_complete; term_complete (symbols, context-aware, options of enclosing head, no evaluate); readline adapter; term_complete_tests; pty complete_* cases
- [x] Phase 6: term_color decision (NO_COLOR, CLICOLOR_FORCE, TERM, per-stream isatty; interactive only); mth_message_set_style; coloured In/Out (\001/\002 on GNU); "took" line ≥ 1 s on a tty; term_color_tests; pty color_* and took_line; check-pipe-protocol
- [x] Phase 7: docs/spec/repl.md + Mathilda_spec.md row; control-flow.md and time-and-date.md (Pause) updates; Pause docstring; changelog 2026-11-09.md REPL heading; SPEC.md §2/§11; building.md; tutorial + book banner; build.yml pty step
- [x] Verify: make clean && make; check-c99/messages/packed-aware/menu-ids/pipe-protocol; USE_READLINE=0 build; ctest -LE nightly (0 FAIL, grep ^FAIL); pty test; valgrind (docker) + leaks vs baseline; reference-name grep on the diff
- [x] Review section: audit table, benchmark medians and noise floor, libedit findings, leak numbers, ctest count, follow-ups for PRs 2-4

### Review (REPL PR 1, 2026-11-11)
Commits: cd687569 (phase 0), eaeb8ecd (1), 6e296319 (2), 5b0e2e5a (3), 86282ac6 (4), 534efef3 (5), f77c2351 (6), a2b899b9 (7), on the 3022bb76 checkpoint.
- **tc_deadline_passed audit:** 36 call sites in 10 files, all class A (clean decline): numloop, reduce_cad (CAD_POLL x17), ludecomp_mpfr, nt_dlog, fi_par, nsum, sparse_la_mpsolve, gb_flint, gb_f4, facpoly_bz_uni. Guarded anyway: root_numeric's session cache (no memoising a declined Root), ludecomp_mpfr's once-per-session warning flags. Added: FactorInteger's split_auto stops climbing tiers on an interrupt (ECM stage 2 never polls, so a Ctrl-C took ~3.5 s; now < 1 s).
- **Performance** (median of 9 interleaved -file runs, baseline 7e7bc9fb vs final branch; A/A noise in brackets): fib[28] -0.35% (-0.21%), Do[f[i], {i, 4*10^6}] +0.44% (+0.50%), Expand[(1+x+y+z)^60] -0.94% (+0.04%), 12 Integrate calls -1.51% (-0.19%). At phase 2: fib +0.91% (A/A +0.68%). Gate (<= +1%) holds; the poll is not throttled.
- **ctest -LE nightly:** branch 645/645 pass, 0 `^FAIL`; baseline 638/638 (the 7 extra are the new suites and repl_pty_test). No pre-existing failures.
- **pty test:** 32/32 on the branch. Invariance cases (pipe, pipe with tty stderr, -file, -file on a tty) byte-identical to goldens recorded from the baseline.
- **Byte-for-byte corpus:** 4086 `In[n]:=` examples from docs/spec/builtins through pipe mode: stdout identical (859 MB); stderr identical except 17 lines of `[x.xx ms]` timing output. 3953 of them as one -file script: stdout (284 MB) and stderr identical after the same timing normalisation.
- **Build:** make clean && make: the same 6 warnings as the baseline clean build (FLINT headers, reduce_companions), none new. check-c99, check-messages, check-packed-aware, check-menu-ids, check-pipe-protocol pass. libmathilda.a: 0 undefined rl_ symbols; T mth_interrupt_pending / mth_interrupt_request present. USE_READLINE=0 (scratch copy): warning-free, no readline linked, baseline fgets banner, Ctrl-C ends the process as before.
- **Leaks (macOS leaks; Docker daemon not running, so no valgrind):** term_lex, term_history, term_complete, term_color, term_interrupt, interrupt suites: 0 leaks each. Interactive session (common script) baseline 0 / branch 0; full script with two Ctrl-C aborts, a prompt Ctrl-C, completion, history recall and the took line: 0 leaks.
- **libedit** (make HOMEBREW= MACPORTS=, links /usr/lib/libedit.3.dylib): Ctrl-C during Do, While, Pause, FactorInteger, CheckAbort, AbortProtect, TimeConstrained and Dialog gives $Aborted; double Ctrl-C exits 130; Ctrl-C at the prompt is ignored (no exit, no submit, line kept); Symbol and unique option completion work; Tab-Tab does not list; prompts are uncoloured; Out and messages are coloured. Multi-line input does not work on libedit (pre-existing: the RET rebinding is ignored there), so the multi-line history and continuation cases fail there as before. The "bind: Invalid command enable-bracketed-paste" line on libedit is pre-existing.
- **Follow-ups:** classic Buchberger fallback after FLINT declines, and GMP-ECM stage 2, ignore the interrupt (finish their step; double Ctrl-C works). Ctrl-C during `$Post`/printing aborts the print evaluation only. PR 2: in-tree editor (would give libedit users line clearing and multi-line), token lexer/highlighting, replace find_unterminated / mathilda_ffi_is_complete with term_lex. PR 3: status line/spinner. PR 4: init.m, themes ($-symbols), slash commands. Pipe-mode (notebook) interrupt is still out of scope.

## REPL PR 2: the input editor (feat/repl-editor, stacked on feat/repl-modernize)
Plan: thoughts/shared/plans/2026-11-11-repl-modernize-pr2.md. Research: thoughts/shared/research/2026-11-11-repl-modernize-pr2.md.
Rules: no version bump; append-only edits to tests/CMakeLists.txt, the changelog and docs/spec/repl.md; term_color.{c,h} untouched; repl.c edits limited to the reader selection, the banner and one result-print line.

- [x] Phase 1: term_width, term_highlight (incremental per-line lexer, symbol classes, styles); unit tests; CMake block
- [x] Phase 2: term_render (grid diff, one write), term_editor (multi-line, keymap, history edges, smart/forced Return, kill/yank, undo, paste, brackets), term_editor_tty (raw mode, restore paths, SIGWINCH, DSR, MATHILDA_EDITOR); repl.c wiring; unit + pty tests; milestone 1
- [x] Phase 3: completion popup (Tab, filter, docstring row, options first, placement, degradation); tests
- [x] Phase 4: Ctrl-R history list; tests
- [x] Phase 5: result colouring (expr_print_to_string, safe subset); tests
- [x] Phase 6: latency gate test (200 lines, < 2 ms, one write, 0 allocs); resize / narrow / UTF-8 / restore pty cases
- [x] Phase 7: docs/spec/repl.md, changelog, SPEC.md
- [x] Verify: clean build, checks, USE_READLINE=0, ctest -LE nightly, pty suite, byte-identical pipe/-file, leaks, latency numbers, readline fallback; /tmp/pr2-body.md

### Review (REPL PR 2, 2026-11-11)
Commits: c30f8472 (phase 1), 45bb2573 (2), 52e9fe72 (3), 6fdc5a2a (4), 226139ee (5), 7d04dbee (6), f1aff3e4 (7), on PR 1's a0c27991.
- **Build:** make clean && make: only the pre-existing FLINT acb.h -Wstringop-overread warnings; none from the new code. check-c99, check-messages, check-packed-aware, check-menu-ids, check-pipe-protocol pass. USE_READLINE=0 (scratch copy, -j4): warning-free, no readline linked, invariance pty cases pass, stdio banner as PR 1.
- **ctest -LE nightly:** 648/648 pass (PR 1: 645 + term_highlight, term_editor, term_editor_latency).
- **pty:** 48/48 (PR 1's 32, two adjusted only for readline specifics: no_sgr checks SGR only; the second-Tab listing is the popup). Readline fallback (MATHILDA_EDITOR=readline): smart Return, Tab, ^C as PR 1.
- **Byte-identical vs PR 1 (a0c27991):** pipe mode over 5157 doc examples: 5151 responses identical, stderr identical; the 6 that differ are RandomReal examples that also differ PR 1 vs PR 1. -file over 4989 parsable examples wrapped in Print (5026 stdout lines, 152451 stderr lines): stderr identical, stdout identical but for one RandomReal line that also differs PR 1 vs PR 1. Goldens (pipe, pipe+tty stderr, -file, -file on a tty) identical.
- **Latency gate** (200-line buffer, 120x40, colour, 3000 keys): mean 22.6 us, p50 25 us, p99 29 us, max 34 us; whole-buffer relex 69 us; 0 allocations; never more than one write per key. End-to-end through a pty: p50 0.05-0.07 ms, p95 0.10 ms, max 0.22 ms.
- **Leaks (macOS leaks):** term_highlight, term_editor, term_editor_latency suites 0; interactive session (multi-line, popup, Ctrl-R, undo, paste, Ctrl-C, resize, Dialog, coloured results) 0.
- **Follow-ups:** Up/Down move by logical line, not by wrapped row; a resize on terminals that reflow may leave a stale row above the area; Dialog reads during an evaluation need PR 3's status line paused (their side of the hand-over).

## REPL PR 3: spinner, status line, progress (branch feat/repl-status)
Plan: thoughts/shared/plans/2026-11-11-repl-modernize-pr3.md. Research: thoughts/shared/research/2026-11-11-repl-modernize-pr3.md.
Stacked on feat/repl-modernize (a0c27991). Shared files append-only: own CMake block, own changelog heading, own repl.md sections; term_color append-only; term_interrupt one counter.
- [x] Phase 1: term_progress stack; hooks in Do, Table, Sum, Product, iter_run (Nest/NestList/Fold/FoldList/NestWhile/FixedPoint); worker counter in five parallel drivers; term_progress_tests; perf check
- [x] Phase 2: term_spinner layout (fit/drop order, colour/plain/ASCII, bar, ETA, took and status lines); TermTone appended to term_color; term_spinner_tests
- [x] Phase 3: term_status forwarder thread (pipe for fd 1/2, ECHO off, 200 ms delay, 10 Hz, col-0 rule), Ctrl-C ^C/quiet period, double-tap exit fn, fatal-signal and atexit cleanup, Dialog suspend/resume, took/status lines in repl.c; term_status_tests; 15 new pty cases
- [x] Phase 4: docs/spec/repl.md sections, changelog heading, Mathilda_spec.md row
- [x] Verify: make clean && make; check-*; USE_READLINE=0; ctest -LE nightly; pty; pipe/-file invariance vs PR 1; leaks; perf gate; TSan driver

### Review (REPL PR 3, 2026-11-11)
Commits: b6abee2e (progress stack), e5ff0bb9 (layout), 985c4f3e (forwarder + REPL), a4697067 (docs), 72db8cb6 (check-c99 guard).
- **Build:** make clean && make: the 6 FLINT header warnings only, none new. USE_READLINE=0 scratch build: same warnings, no readline linked, fgets loop unchanged, no spinner.
- **check-*:** check-c99 (after 72db8cb6), check-messages, check-packed-aware, check-menu-ids, check-pipe-protocol pass.
- **ctest -LE nightly:** 648/648 (PR 1: 645 + term_progress/term_spinner/term_status), 0 FAIL. Built with -DCMAKE_C_FLAGS=-O2 -j4 for disk space.
- **pty:** 47/47 (32 PR 1 + 15 new).
- **Invariance vs PR 1 (a0c27991):** 500-request NDJSON and 600-statement -file corpora: stdout and stderr byte-identical, no ESC bytes; pty goldens from 7e7bc9fb pass.
- **Leaks (macOS leaks):** interactive session with spinner/Print/progress/Dialog/Ctrl-C: 0 (PR 1: 0). term_spinner_tests 0, term_status_tests 0, term_progress_tests 7 nodes / 480 B: the deliberate TimeConstrained timeout through nested loops (documented siglongjmp leak) plus one 64 B node in a Nest case that does not reproduce in isolation or in the binary.
- **Perf (median of 9 interleaved -file runs, PR 1 vs branch; A/A in brackets):** fib +0.87% (+0.32%), Do 4M -0.33% (+0.59%), Expand -0.08% (+1.69%), Integrate x12 +1.04% (-0.93%). Loop extras: FoldList 1.5M -0.34% (+1.22%), NestList 1.5M +1.07% (+1.06%), 1000 Nest calls -0.04% (-1.71%).
- **TSan** (Apple clang, driver over term_status/spinner/progress with stubs): only the 4 by-design racy reads (progress depth/slots, worker count, dispatch head); 0 with those suppressed.
- **Deviations:** no MemoryConstrained exists (memory share is of RAM; hook provided); Map not tracked (does not evaluate its elements); status line off by default; NO_READLINE builds get no spinner.
- **Rough edges / follow-ups:** Run[] children see a non-tty stdout during evaluation; Ctrl-Z mid-evaluation leaves the line and ECHO-off until resume/shell reset; SIGKILL cannot restore ECHO; the live head can flicker between builtins; Linux not run locally (CI runs the pty suite); FoldList[g, x, Range[300000]] segfaults (deep nesting) in PR 1 and here alike.

## REPL PR 4: slash commands, themes, mods, Monitor; PR 2 + PR 3 merged (branch feat/repl-menus)
Stacked on feat/repl-editor (PR 2) with feat/repl-status (PR 3, 8c9ac092) merged in.
- [x] Merge PR 3 into PR 2: conflicts in Mathilda_spec.md, tests/CMakeLists.txt, changelog, todo, repl.md, pty harness; editor/spinner hand-over verified; 6 combo_* pty cases
- [x] Slash-command menu (leading '/' on an empty buffer only; never evaluated): /help /theme /history /timing /statusline /clear /mods /quit + mod commands
- [x] Themes dark/light/high-contrast/mono/ansi; 24-bit/256/16/none from COLORTERM/TERM; NO_COLOR wins; /theme picker with live preview (Return applies and saves, Esc reverts); ~/.mathilda/config; MATHILDA_THEME
- [x] Mods: ~/.mathilda/init.m + mods/*.m; SlashCommand[]; $PreRead/$Pre/$Post/$PrePrint; /mods; failures reported once
- [x] Monitor[expr, mon] in the status line
- [x] Polish: Ctrl-Z at the prompt and under the spinner; no cursor-query wait; Up/Down by wrapped row; redo (Alt-_); banner; docs/spec/repl.md rewritten
- [x] Verify (below)

### Review (REPL PR 4, 2026-11-12)
Commits: 097dd288 (merge), f9073acb (PR 4 core), bb8c6ba4 (tests), ad060249 (docs/polish), 2eacd69b (dark palette below 24-bit, latency gate with the thread).
- **Build:** make clean && make: only the pre-existing FLINT acb.h warnings. USE_READLINE=0 scratch build: same, no readline linked, stdio loop unchanged ("/help" is a parse error there, as before).
- **check-*:** c99, messages, packed-aware, menu-ids, pipe-protocol pass.
- **ctest -LE nightly:** 652/652 (PR 1 645 + PR 2's 3 + PR 3's 3 + term_menus_tests), 0 failures.
- **pty:** 83/83 (PR 1 32, PR 2 16, PR 3 15, 6 combo, 14 PR 4).
- **Invariance vs PR 1 (a0c27991), doc-example corpus, streamed through sha256:** pipe stdout identical (8251 lines, c94f4ce5...); -file stdout identical (3999 lines, 7aebd3f0...); no ESC bytes. Stderr (157602 / 157554 lines) differs on 11 lines in each mode, all `[x ms]` timing lines; PR 1 vs PR 1 differs on 18 / 13.
- **Leaks (macOS):** term_menus, term_editor, term_highlight, term_spinner, term_status: 0. term_progress: 7 nodes / 416 B, the documented TimeConstrained siglongjmp case from PR 3. Interactive session (slash menu, theme picker apply/cancel, mods incl. failing ones, mod commands, Monitor, Dialog, Ctrl-C, resize): 0, via `leaks <pid>` on the live process.
- **Latency:** term_editor_latency_tests p50 26 us, p99 35 us, max 82 us, 0 allocations. Pty e2e with the status thread started: p50 0.04 ms, p95 0.05 ms, max 0.12 ms.
- **Perf (-file, medians, PR 1 vs branch, A/A in brackets):** 9 rounds: fib +1.22% (+0.71%), Do 4M +0.45% (-0.54%), Expand +1.80% (+3.75%), Integrate -1.82% (-0.49%). 15 rounds: fib +0.02% (-0.54%), Do +1.70% (+0.00%), Expand -1.33% (-2.45%), Integrate -3.35% (-2.29%). Focused Do 4M, 15 rounds: branch +0.86%, PR 3 +0.12%, A/A +0.74%.
- **Deviations:** Ctrl-Z pty case runs under a job-control wrapper (a pty child's group is orphaned); dark uses the terminal palette below 24-bit; commands go into history; Monitor updates on loop steps and the 128-step evaluator tick; key-hint footer and input box not done.
- **Rough edges / follow-ups:** no OSC 11 background detection; Monitor text is shown in InputForm (strings quoted); a late cursor-position reply after very fast typeahead might echo; the spinner clears with EL before each frame.

## Bronstein completion campaign (2026-11-14) — one simple radical, full decision procedure

Plan: `src/internal/bronstein/BRONSTEIN_PLAN.md` § "2026-11-14 — Completion campaign".

- [x] Phase 0: soundness — (a) rt_field_integrate certification scopes + Cos[E^x] surface-arg bug fixed, (b) structure theorem tri-state, (c) refuted (Def 2.21 allows logs of any k-element) — v0.6545
- [x] Phase 1: failure taxonomy, Integrate::incomplete (Method + cascade), completeness gate — v0.6545
- [ ] Phase 2: C substrate
  - [x] WeakNormalizer over k(t); ParametricLogarithmicDerivative (exact); RdeSpecialDenomExp / RdeBoundDegreeExp / RdeBoundDegreePrim(db=da) cancellation; PolyRischDECancel log-derivative branch; dependent-tower detection — v0.6546
  - [ ] rewrite dependent Log/Exp monomials into an independent tower
  - [ ] ParamRischDE (Ch. 7) + LimitedIntegrate with new logarithms (removes "limited integration undecided", "log-derivative branch integral undecided")
  - [ ] rt_field_integrate completeness (m > 1 new logs, mixed resultants); constant fields in C
- [ ] Phase 3: Shape A completion (.m)
  - [x] front end: cyclic compositum as one radical (E6b), E^(r Log a) + log-linear exponent split + monomial pruning (E6c), reducible logs via kappa (E6a); fix C dependent-log retry wrong answer (Log[x^2]/x) — v0.6547
  - [x] compositum up to a locally constant sign (E6d) — v0.6549
  - [ ] multi-kappa / kappa-in-denominator certificates; units of order > 2 (Phase 4)
  - [ ] C: Log[x^2] as its own monomial (RischTranscendental leaves Int Log[x^2]/x unevaluated now)
  - [ ] PRE-EXISTING (found by the E6a review, also on main): PossibleZeroQ[Log[E^x] - x] is True (false zero; -2 Pi I for Im x in (Pi, 3 Pi]) so Integrate[(Log[E^x]-x) Sqrt[Log[x]] + 1/x, x] = Log[x] (wrong); Integrate[(Log[x^2]-2Log[x]) Exp[x^2], x] = Indeterminate (Automatic cascade; Method->Bronstein certifies); Integrate[Exp[x + Log[x^2]/4], x] -> uncaught Throw[..., "PIM"]
  - [x] #9 genus >= 1 special places (E3: specialization + two primes with special places; goodQ hook) — v0.6548
  - [ ] perf: three-radical compositum D[x^2 Sqrt[x] (x+1)^(1/5) (x+2)^(1/3)] (Kummer Z/30) > 300 s; Sqrt[x](x+1)^(1/5)(x+2)^(1/3) > 120 s
  - [ ] perf: D[Log[y+u] + 2 Log[y^2+u y+u^2]] on y^3 = u^3+u+1 takes 225 s (profile the torsion/principal steps)
  - [x] #12 weights: theorem E6e (they vanish), Internal invariant; exp special places keep the site — v0.6550
  - [ ] perf: 13 of 120 random m = 3,4 components time out at 30 s
  - [ ] brParamIntegrate -> LimitedIntegrate; LogPart:171; Divisors multi-ramified (E5); Tower:logrel/exprel robustness
- **Known open gaps: the machine-checked register `tests/bronstein_paper/open_gaps.m`** (Part D of
  docs/notes/bronstein_extensions.tex; nightly ctest bronstein_open_gaps_stress). Every newly found gap
  goes there with an example the same day; closing one moves it to examples.m.
- [x] Adversarial reviews of Bronstein / Trager / PMT (2026-11-14): false certificates in all three fixed (v0.6555); open findings in open_gaps.m
- [ ] **Close the gap register (user, 2026-11-14), in batches, worst first:**
  - [x] A wrong answers / lower layers: G-core-1 (policy), G-nf-7, G-core-2, G-core-3, G-core-5, G-core-7 — v0.6557; G-core-6 — v0.6558
  - [x] B internal errors: G-sign-2 (PZQ ambiguous-cut re-draw), G-adv-b2, G-adv-b3 (explicit log expansion in the kappa split), G-adv-p4 — v0.6558;
        G-nf-5 / G-nf-9 need field-aware arithmetic over Q(constants): moved to C (4.3b)
  - [x] C Phase 4.3b (C1-C8 done, v0.6559-v0.6566; open: G-nf-10/11, G-perf-4/5, G-core-8/9): fieldNF constant field through Trager/Bronstein (G-nf-3/4/8), NF mod p (G-nf-6), compositum (G-nf-2)
        Design (survey 2026-11-14): K0 = Q(gamma), gamma a primitive element of the constants, as F0 = fieldNF[g, mu, gamma]
        with "consts" reps; the field layer (kc/rc/kGCD/kExtGCD/kDivRem/af*) is already exact mod mu -- thread F0 above it.
        - [ ] C1 constantBaseField[] (Common/Residues): F0 from tragerAlgConstants (+ I); fieldConstRep into g; unit tests
        - [x] C2 (part) base-field ops over K0 via Extension -> Automatic (tragerSquareFreeList/Together/GCD, rc[fieldQ]) — v0.6559
        - [ ] C2 rest: integrateComponent F = F0; hermiteReduce[F, B, f] / hermiteSolve via kGCD/kExtGCD/kDivRem;
              squarefree over K0 (Yun with kGCD); afInverse[F, B, a]; regularAtInfinityQ; rationalIntegral over K0
        - [x] C3 residue/log fields relative to K0 — v0.6562 (fieldOfRoot, kcConstQ/constNF, brFieldOver consts, trace shortcut off). Was: traceCertificateAt / tragerOrbitLogTerms / kauersTraceNF / brOrbitTerm build
              ABSOLUTE fields (residueField-style ToNumberField over q's roots + constants), never fieldNF[Z, q] with radical
              coefficients; residueFieldTower carries "consts"; factorOverField over a field containing K0
        - [x] C4 monic normalisation over K0 — v0.6563 (tragerMonic; G-perf-4 recorded). Was: at every FactorList / PolynomialGCD (G-nf-8)
        - [x] C5 mod p at a degree-1 prime of K0 (G-nf-6) — v0.6559 (gfConstRoot/gfConstImage; certificate still demoted). Was: root r of mu mod p chosen once per p (gfConstRoot, like
              gfSqrtMinusOne); gfMod maps consts via reps; goodPrime adds disc(mu) / denominators; rho filter on the consts reps
        - [x] C6 Bronstein k arithmetic over K0 — v0.6564 (brSplitSquarefreeNF, Hermite over fieldFn+ext, brCancelK, tragerTogether fallback; 2 false certificates fixed). Was: brK0Field = fieldFn[syms, K0 ext]; brFieldOver keeps "consts"; Hermite/RDE over k (G-nf-5/9)
        - [x] C7 compositum over K0 (G-nf-2) — v0.6564 (tragerExtractRadicalContent; negative content G-nf-11 open)
        - [x] C8 part 1: adversarial review (14 false certificates in the orbit log part, fixed: relativeStructure/relToZ/relTrace, radical generators) — v0.6565
        - [x] C8 part 2: nfDemoteCertificate removed — v0.6566 (reruns clean: 191 review sweeps, 160 battery cases, 34 cross-checked certificates) (reviewer sweeps 191 cases: 0 false; FriCAS + group-law cross-check of 34 certificates: all confirmed)
  - [x] D scope — v0.6567: G-trig-1 + G-nf-11 (brSignMerge, E6d.1), G-red-1 (E6a.3, kappas in 2 Pi I Q), G-qi-1 (Gaussian coefficients in limited integration), G-adv-t4 (algebraicNumberQ over Q(i)), G-core-4 (C limited integration by derivative); no tangent monomial needed (TrigToExp over Q(i) decides; hypertangent only for real-form presentation, G-pres-1)
        open: G-sign-1 (sign -1 only on a cut: needs the components of the complement of the cuts); kappas outside 2 Pi I Q (Schanuel)
  - [x] E performance — v0.6568: G-adv-t2 (Resultant cancels; logDerivativeNF numerator norm), G-adv-t3 (Root opaque in reduceRadicalPowers), G-perf-1 (powerBasisInverse shortcut), G-adv-b5 (C log/ArcTan fold by derivative); FALSE CERTIFICATE in the C ArcTan obstruction over complex towers fixed; G-perf-4 partial (norm generator, primitiveFieldByNorm)
        open: G-perf-2/3 (idealTimes over Fn with an algebraic extension, 56 s per product), G-perf-4 rest (kNorm with radical coefficients: relative residue fields over K0)
  - later phases: G-param-1 + G-adv-c1 (4.4), G-mid-1 (5), G-adv-p1 (PMT tower independence)
- [ ] Phase 4: constant fields (NF, Q(i)+trig, parameters)
  - [x] 4.1 Q(i) with a literal I: tragerFactorList, residue fields containing i (fieldSubI), mod-p refusal, Q(i) coefficient tests — v0.6551
  - [x] 4.1b I mod p (gfMod, goodPrime consistent root), Gaussian residue polynomials, Gaussian kappa — v0.6554
  - [x] 4.2 trig front end (TrigToExp) — v0.6554
  - [ ] presentation: Root objects in Sqrt[Tan[x]]-type answers -> radicals / real form; Trager:residue-field-QI (tower method over Q(i))
  - [ ] 4.3 general number fields (fieldFn[vars, {alpha, mu, theta}]); 4.4 symbolic parameters (E4)
  - [ ] flaky: integrate_cascade_trager_bronstein_tests:89 -- also seen ALONE (2026-11-14, ~1 in 3); $MessageList is EMPTY when it fires and no anonymous mth_msg_note_fired runs (lldb), and it passes under lldb: a timing-dependent Check frame marked without a recorded message (suspect: a TimeConstrained unwind around a Quiet/Check frame)
- [ ] Phase 4.5 (added 2026-11-15, user; before 4.4): efficient ideal and field arithmetic as a REUSABLE C LIBRARY (user: "in C so it can be reusable elsewhere") — plan in BRONSTEIN_PLAN.md "Phase 4.5"
  - [ ] C module (fields kf_*, polynomial matrices kpm_*, ideals afid_*), public header, FunctionField` builtins + docs; .m clients switched; .m route kept as cross-check, then retired; no-FLINT entry points decline
  - [x] benchmark harness (tests/bronstein_bench/capture.m, ideal_ops.m; 119 frozen calls) — v0.6569; [ ] nightly ratchet
  - [x] spike — v0.6569: custom gr ring Q(p)[t]/(mu) (src/poly/ffield/), "Parameters" in the FLINT` kernels; 15-80x on most ops, 0.7x on the G-perf-2 product (coefficient growth) -> evaluation/interpolation kernel next; NativeFn off by default until then
  - [x] oracle stress test vs PARI/GP and the reference CAS (tools/ffield_stress/, 1200 cases, 0 failures) — v0.6569
  - [ ] two-element representation as the primary ideal form (product, power)
  - [x] native Fn ideal kernel (the spike's choice), certified in characteristic 0 — v0.6570: certified multi-modular driver (ff_modular.c) + Hermite form (ff_hnf.c) + xgcd (ff_xgcd.c); NativeFn on; G-perf-2 2.9 s, G-perf-3 15 s (closed)
  - [ ] parameters in the entries: evaluation/interpolation over the parameters (today the direct ff_fnx elimination)
  - [x] lower layer: Together over Gaussian coefficients — v0.6571: two stages (free I, then one Q(I) reduction), 29.6 s -> 0.66 s; balanced-tree Plus in to_mpoly/to_mpoly_kernels; exposed + fixed Solve missing -q^2 squares (residue integral wrong answer). Open: unit normalisation of Gaussian Together
  - [ ] residue fields relative to K0 (relative norms/traces); modular norms (kNorm/Resultant by CRT)
  - [x] theory note E7 (written v0.6570: Thms E7.1, E7.3, the identity check; addendum v0.6573) + adversarial review; unit/property tests; exit: G-perf-2/3 < 20 s (MET v0.6570), G-perf-4 closed (MET v0.6573: kauersTraceRel through the absolute field; false-certificate guard residualCanonicalQ)
- [x] Field-arithmetic performance pass (2026-11-15, user: "significant performance improvements for the field arithmetic, then return to the Bronstein plan") — v0.6572
  - tools/ffield_bench/bench.py (Mathilda vs PARI/GP vs reference CAS; developer tool)
  - fixed: PolynomialGCD over Q(Sqrt[2]+Sqrt[3]) wrong (tower engine, dependent Sqrt[6]); PolynomialGCD hang over Q(I, Sqrt[3]) (each Complex an atom)
  - xgcd adaptive budget + batched CRT + integer certificate (rec4 23 s -> 1.3 s, PARI 3.45 s); ff_gcd_modular (deg 48: 27 -> 2.2 ms, PARI 1.8); Factor over K via univariate kernels (411 -> 78 ms, PARI 4)
  - [ ] open: Factor 1.5-20x PARI (degree-2n norm factorisation); Expand over radicals; small-call conversion overhead
- [ ] Phase 4.4: symbolic parameters (plan approved 2026-11-15; BRONSTEIN_PLAN.md "Phase 4.4: plan")
  - [x] theory note E4.4 (a-e) + adversarial review; corrections applied v0.6574 (x^a E^x counterexample, degeneracy locus countable, compositum goodness, normalisation lemma, Hilbert 90 via H^1(G, Lbar*), one common denominator, whitelist)
  - [x] 1 soundness guards (gfMod, residualCanonicalQ, brBCLimited, brGammaForm, brAlgReduceY) -- residualCanonicalQ is a whitelist (v0.6574)
  - [x] 2 Trager constant field (tragerParams, baseField[], extField, fieldFn residue fields, qBasisParams, dropConstantContent) v0.6574; lower layer fixed on the way: N[Root] with machine coefficients at MPFR precision, RootSum numeric, Slot NHoldAll
  - [ ] 2b ff_fnx with mu over Q(p) (native kernels for parametric residue fields; today the package routines -- the M1 examples run in 0.1-0.3 s, not urgent)
  - [x] 3 torsion by specialisation of the parameters (N0 then principality over C) v0.6575 -- Trager-level paramSpecialization in TorsionModP.m; torsionOrderWith (ideal builder, Bronstein special places) still declines (step 5)
  - [x] 4 Trager front end + pinned tests (lifted v0.6574: params_ok in test_trager_integrate.c; Sqrt[a]-constant refusal pinned as Integrate::incomplete 2026-11-16)
  - [x] 5 Bronstein over Q(a) v0.6578 (brFn/brWithParams fields, RischDECertified 5-arg params, brConstantEquations, kappa in Q(a), per-orbit residues, special-place torsion by specialising params; kappa/sign region checks decline with params) -- open: Q(i)/radical constants + params, Sqrt[a] radicands, non-binomial deg>=3 log terms outside orbits
  - [x] FIXED v0.6588 (Roach`verifyD samples parameters on both sides; RoachMeijerG stage, table entry (b+t)^-a valid only for b not in (-inf,0]). OPEN: indefinite Integrate ignores Assumptions, so the a > 1 answer is also rejected. Was: `Integrate[x^2 Sqrt[-1 + a + 2 x^4], x]` is WRONG on part of the line -- the elliptic answer carries `Sqrt[-1 + a] (..) Sqrt[1 + 2 x^4/(-1 + a)]`, a `Sqrt[c] Sqrt[u] -> Sqrt[c u]` merge that fails once the radicand changes sign (D[F] = -f for x past the real root when a < 1). Pre-existing stage, not Trager/Bronstein; with a numeric constant the cascade returns an Inactive form instead
  - [x] 6 cascade A/B v0.6587 (benchmarks/258-parametric-ab): $CascadeParameters = {"Trager"} default, Bronstein opt-in (~110 much larger answers); PMT Kummer pieces try PIM for 3 s first; Trager parametric presentation (log combine, monic logands, RootSum tidy). 239 better / 3 worse / 0 new WRONG. Open exceptions:
    - [ ] trager-evensub-005 `x/(Sqrt[1 + a + x^4] (1 + x^2 + x^4))` 107 -> 280 leaves (RootSum presentation over Q(a))
    - [ ] cM-2-67 `E^x (E^x - 2)/(Sqrt[2 + a + E^x] (1 - E^x + 2 E^(2 x)))` 78 -> 179 (PMT Kummer piece, Trager log part over Q(a))
    - [ ] cA-1-263 0.04 -> 10 s (a Together in xPowerReduce hits its budget before falling back)
    - [ ] the C cascade sums stage pieces without a log combine (genus1-2-11 seen once; zero-sum Log coefficients survive)
  - [x] (v0.6589: rt_solve_always_params rejects atom/parameter rules at the 6 Risch ansatz sites) SolveAlways also solves for non-variable atoms (SolveAlways[Log[c] - r c == 0, {c}] -> {{r -> 0, Log[c] -> 0}}); risch_structure.c now certifies outside the solver (v0.6586), check risch_singleext.c / risch_field_integrate.c for the same exposure
  - [ ] Integrate[E^(-c x)/(a E^(c x) + b)^(5/2), x] (Automatic): numerically right but PossibleZeroQ fails and ~18 Solve::nsdim messages print; Method -> "Bronstein" is clean since v0.6586
- [ ] C Risch DE completeness campaign (before Phase 5; plan ~/.claude/plans/what-is-next-in-graceful-haven.md): close all BASELINE_C marks + the Phase 2 .m sites
  - [x] Step 0 v0.6603: no certificate over a Liouvillian primitive tower (released false cert: E^u (Erf+Erfc), 1/u + E^u (Ei[Log]-li)); auxiliary integrals in their own decision scope; 7 defensive marks -> CAS_FAILURE_MARKS (gate 47 + 19). Finding: the mark-frequency table overcounts (marks from the integration pass before the decision); order the rest by marks of UNDECIDED cases
  - [~] Step 2a v0.6607: x-ArcTan over a complex tower folded (QI 109 -> 112). Open: reducible log with a non-constant coefficient (needs the exact constant offset), rt_newlog_certificate generalisation
    - Step 2b (exact-constant fold of a reducible log with a non-constant coefficient, C solved from D[Rs] = r) built and REVERTED 2026-11-18: A/B vs v0.6607 identical on every hunt; instrumented, the pending fold is reached 24 times and never solves -- every hit is the integration-mode higher-monomial mapping (rt_limited_field_integrate's br back-map comment), where Rs is not an antiderivative of r at all (residual -2 rmR1 - 2 C). The 118/119 -> 120 gain quoted earlier was against a dev build, not the tag
  - [x] Step 7 v0.6606: exact base RDE over numeric algebraic constants (two released false NoSolution fixed; F9 True 297 -> 358). Open: answers print Sqrt[5 + 2 Sqrt[6]] / (-2)^(1/3)(-1)^(2/3) (ToRadicals of RootReduce's Root forms -- recover coefficients in the input's radical basis); degree cap 8 (AlgebraicNumber representation); tower k(x)[t] arithmetic over Q(alpha) (Together bail, memory note project_together_algebraicnumber_denominator_bail) -- the tower RDE marks its "no"
  - [ ] Observed (pre-existing at v0.6597, bisect further): Integrate[E^x Cos[x], x] and E^(2x) Sin[3x] return complex exponential forms ((1/4+I/4) E^((1-I)x) + ...), not the real E^x (Cos + Sin)/2
  - [x] Step 1 v0.6605: tower-variable logs folded by the structure theorem (D[ArcTan[E^u]^3] decided; hunt undecided 25 -> 6); integrate-in-K three-way (independent new logs prove none; D H = c via the log-derivative branch). Pass-2 decide integration still declines silently on Q(i)(x, Log x) for 2 w^2 Log[x]/x (pass 1 decides it); LimitedIntegrate lower-undecided remains a blocker in 2-3 hunt cases
  - [x] Step 8 v0.6609: dependent logs eliminated (member Log[v] = Sum r_j t_j + c, c exact, branch multiple from samples; decide = positive reals + tower-identity check, integrator = wide samples only). Main hunts 120/120 in every family (QI 112 -> 120); dependent-log hunt (scratch dephunt.m) 80/80 x4 (v0.6607: 70/78/78/80); 0 false certs. Open: one transcendental constant only (Pi or one Log[q])
  - [x] Step 3a v0.6620: parametric Risch DE by linear constraints (rde_tower_param, builtin Risch`ParametricRischDE). RHS exits drop their part, the residual is a linear constraint on the c_i, solved at the end; cancellation case = linear pass (exp decoupled; prim carries a fresh lambda z per degree = LimitedIntegrate). Seeded hunt (scratch phunt.m, 4 families x 25) 100/100 solved + verified, 0 false NoSolution; 4/4 non-elementary RHS proved. Resumed after a machine crash mid-step (the RHS-site conversions survived uncommitted). Open: tangent boxes (marked), undecided log-derivative on the pass (marked)
  - [x] Step 3b+3c v0.6621: RT_PRIM top = primitive branch of rt_field_integrate (was routed as an exponential); LimitedIntegrate via rde_tower_param (i >= 1), bottom by the decoupled tau^k Laurent term (eta = g tau^k, tau the exp directly below); rde_tower accepts RT_PRIM; rt_tower_prims_certified (Int eta decided non-elementary over K_{i-1}, over the tower) replaces the step-0 demotions; Pi = parameter in log/trig-free integrands (no Erf scaling needed). primhunt (scratch, 117) 109 True / 5 False / 3 undec, 0 false certs; A/B vs v0.6620 on 235 hunt integrands: Integrate verified 37 -> 229, EIQ decided 2 -> 229, 0 regressions, 0 WRONG
    - [ ] follow-ups: li at theta^0; an exponential with a level between it and theta (Log[x] Erf[1 + x]: reorder the tower or carry c down a primitive level); eliminate a dependent primitive (Erfc beside Erf, step-8 analogue)
  - [x] v0.6622 silent declines: hunts recovered into tools/bronstein_hunts (run.sh); every UNKNOWN exit of rt_decide_field/rt_decide_tower marked (ratchet scans integrate_risch_transcendental.c); tower order made topological (E^(u Tan[1 + u]) below Tan[1 + u] refused the tower); IntegrateHypertangent's no certified over k = C(x) real Tan, coupled system via RischDECertified. f8 seeded 280 -> 288 True, 0 false certs, 5 new random-half Falses (2 checked by hand)
    - [x] the 27 F9 "decide: integrand not rational in the tower" (v0.6624): exact_poly_div's base case takes a numeric radical divisor as a unit (certified minpoly inverse; off for nested radicals and in the linalg divider), PRS gcd radical unit stripped. f9hunt2 undecided 91 -> 44, the mark gone (54 cases carried it), True 357 -> 400, 0 false certs. Open: the remaining 44 are "base: algebraic constants outside the exact mode" (exact tower arithmetic over Q(alpha))
    - [ ] SEGFAULT (pre-existing, v0.6621 too): Risch`ElementaryIntegralQ[Together[D[E^(Tan[1 + u]^2)/Tan[1 + u]^2 + E^u u Cot[1 + u]/(1 + Tan[1 + u]^2), u]], u] dies after ~4 min: stack overflow inside GMP __gmpn_toom44_mul (crash report Mathilda-2026-11-19-1851*.ips), i.e. a coefficient explosion feeding a huge multiply; next: `sample` the live pid at ~3 min to see which Risch/Together stage grows it, and a size budget there
    - [ ] F12 "decide: dependent monomials" (one composite-exponential case)
  - [x] v0.6627 step 4 groundwork: Tanh / tan-over-Q(i) / several-tangent hunts written (tools/bronstein_hunts); tower aliases (E^(2u) of the E^u level) in the ordering and E^(q a) -> t^q substitution; rt_field_rde dispatches an RT_PRIM lower top (missed in 3b); hypertanh polynomial reduce: polynomial precondition + termination guard (one-sided 1/(1 + Tanh) pole looped); single-kernel stages gated by a structural scope test (33 s -> 0); verifier normalises Log arguments (a correct antiderivative failed after 58 s); MATHILDA_RT_PROFILE stage profiler. Tanh 97 -> 125 True (undec 32 -> 2), tan/Q(i) 126 -> 143 (undec 10 -> 0), 0 false certs
    - [x] v0.6631 step 4, the cost of checking: exact exponential normal form in the zero test (rt_exact_zero_trigexp / rt_expnorm; E^Tanh[u] spellings), rt_answer_verified cheapest-first, no real reconstruction under the decision, no second check of the tower-verified recursive case. Tanh TO 34 -> 5, tan/Q(i) 15 -> 3, several tangents 3 -> 0, f8 unchanged; 0 false certs (bronstein_extensions.tex T15)
    - [x] v0.6633 step 4: dependent exponentials as tower members (rt_dependent_exp_rule: integer k_j and integer offset c; E^Tanh[u], E^Tanh[1 + u] decided False; Tanh random undec 5 -> 1; bronstein_extensions.tex T16)
    - [x] v0.6635: integrate_risch_transcendental_tests' intermittent $Aborted / stack overflow / abort in exit() -- a TimeConstrained timeout siglongjmp landing mid-print left an open_memstream with buf/len in a dead frame installed as the print sink (random stack corruption); capture records in a static pool, mth_print_mark/unwind in tc_run_guarded_mode, rat.c depth counters registered for unwind
    - [ ] still flaky under heavy load: integrate_cascade_trager_bronstein_tests:117 (Check[Integrate[5/((x - 3) Sqrt[x^3 - 2]), x]] gives "msg" when the special-function stage does not answer in time) -- recheck after v0.6635
    - [ ] same class as v0.6635, not fixed: random_pop_seed (src/random.c) frees g_rand_state then reallocates -- a deferred-jump safe point inside it leaves the state dangling (one double free seen in random_pop_seed <- decide_schwartz_zippel_core, possibly a side effect of the print corruption); make the pop allocation-free + a depth unwind
    - [x] v0.6638 step 4 over k(i): Gaussian offsets via a symbol Z for E^I (Lindemann-Weierstrass); constant exponents spelled with u (D w = 0) map to E^a Z^b and are not levels (a false "no" on E^(I u) Tan[1 + u] while it was written); rt_tower_back_rules; gausshunt.m (undec 24 -> 9, 0 false certs)
    - [ ] gausshunt timeouts 13 -> 20 with the Gaussian rule: profile the new timeouts
    - [ ] parallelmixedspecial / parallelmixedtower / integrate_gr132_1 run 70-100 s standalone and 115-128 s under ctest -j8, against test_utils.h's per-suite alarm(120): SIGALRM under load (2026-11-20; a sample of parallelmixedtower shows .m Module/Plus time, none in the Risch code) -- split the suites or raise their alarm
    - [x] v0.6639 step 4: the RDE over a split tangent level (Tanh; Tan over k(i)) by the Moebius change to theta = (alpha + t)/(alpha - t), an exponential (rde_tower_mobius; T17); rdetanhunt.m 121/240 -> 240/240 solved, 0 false NoSolution
    - [x] v0.6640 step 4: IntegrateHypertangent's "no" over a tower, Tanh or k(i) decided by the Moebius change (rt_field_mobius, shared rt_tower_mobius; T17 integration side); single tangent level only (two tangents: Tan[u/2] beside Tan[u] grew past Together, >120 s); Tanh[Log[x]]-type rational-after-TrigToExp integrands True; hunts 0 false certs, tanh/tani/f8/gauss undecided down
    - [x] v0.6641 step 4: LimitedIntegrate below a logarithm -- a theta^{>=1} coefficient whose lower integral keeps a new logarithm proved independent (rt_reduce_new_logs status 0) is a "no" ([SI] 5.8, T18); before, the ArcTan fold's check saw only logs of x, accepted Log[1 + E^(-2u)] as an element of K, and the bottom integrated it as a constant (wrong Q, undecided). Log[u] Tanh[u], Log[u] Tan[u], Log[u]/(1 + E^u), Log[1 + u] Tanh[u] False; new limhunt.m; a fold of an UNDECIDED leftover log (status -1) taints the run (RT_DEC_TAINTED: no later certificate; the first version gave 3 false certs, limhunt 1801)
    - [ ] step 4 remaining: c1/c17-type single-kernel stages (rt_exp_poly_case 24 s, rt_frac_case 10-12 s) still slow to decline multi-kernel Tanh integrands; an undecided leftover log (status -1) still goes to the fold (needed for True answers, limhunt 1802)
    - [ ] TimeConstrained overran 40 s budgets to 210-290 s inside the verifier (Together/Simplify on large residuals, 2026-11-20); the cooperative abort (v0.6623) is not polled there -- other session's area, not fixed here
    - [ ] PRE-EXISTING at v0.6624 (not campaign): time_constrained_tests and tc_binding_unwind_tests fail ($Context/$ContextPath after a TimeConstrained abort) -- probably v0.6623's TimeConstrained rewrite; reported to the user
  - [ ] Remaining: [ ] 2 generalised rt_newlog_certificate (re-base on 3a; its mark fires 0 times in the hunts at v0.6621); [x] 3 primitive top; [ ] 4 split special part (Tanh, tan over k(i)); [ ] 5 CancelTan homogeneous; [ ] 6 several tangents; [ ] 9 .m sites
- [ ] FriCAS-comparison plan (2026-11-20; BRONSTEIN_PLAN.md "Plan from the FriCAS comparison"; benchmarks/BRONSTEIN_VS_FRICAS.md). Each item closes with a rerun of make bench-integrate-vs-fricas
  - [x] C0.1 v0.6642 (D = Log[G] - L symbolic; interval-constant only inside a definite integral, decline across a jump; 5-point check) WRONG (pre-existing): Integrate[I x^2 Log[-I + Tan[2 x]], x] (Automatic, PolyLog stage) wrong past the Tan pole at Pi/4; Integrate[Log[-I + Tan[2 x]], x] off by 2 Pi I there -- Log of a tangent rewritten as logs of exponentials, valid on one branch interval
  - [x] C1.1 v0.6643 (393/400) Automatic returns an Inactive[Integrate] rewrite on 35 class-A integrands Trager certifies non-elementary (x^3/Sqrt[2 + x^6], 1/Sqrt[-1 + x^6]): class A decided 364 -> 400
  - [x] C1.2 v0.6643 (early Risch probe, lean speculative Linearity, Risch cert skips PMT/Goursat; 259 timeouts 34 -> 6; left: tan-elem-9 > 120 s, tani-rand-17 LogByParts 34 s) DerivativeDivides (stage 12) 57.7 s ahead of a 25 ms Risch answer: 34 Automatic timeouts on 259 (587 -> 616)
  - [x] C1.3 v0.6643 (4/4) Method -> "RischTranscendental" unevaluated where ElementaryIntegralQ is True (tanh-rand-27, tani-elem-30, gauss-elem-25, gauss-elem-33)
  - [~] C2 v0.6644: C2.1 dependent exps read downwards + composed eliminations, C2.2 RootSum of a rational body (+ lower layer: Cancel over Q(i) with numeric constants -- a false cert in the first version); left: prim bottom (li / exp not directly below, 5), gauss-rand reduced eq. not polynomial, tan-elem-26 timeout. Was: C2 transcendental decision, 26 undecided + 3 timeouts on 259: dependent monomials 13 (rational relations; step 8 extended), field integrator no verdict 10 (silent exits), LimitedIntegrate 11 (step 2 + step-3 follow-ups), reduced equation not polynomial 5, the 3 elementary cases FriCAS decides (tan-elem-26, gauss-elem-33, f12-elem-7)
  - [x] C3.2 v0.6645 (brKummerSplit, Galois components, E8; class B decided 92 -> 121, square roots only -- higher roots need zeta_n) several independent radicals (31 B cases, FriCAS decides all): component-wise integration f1(y1) + f2(y2) first (Kummer independence note), then a primitive element + Trager
  - [ ] C3.1 transcendental Risch over an algebraic base (47 B cases, 36 FriCAS decides) = Phase 5, moved up; start with one Exp/Log over Q(x)(y)
  - [~] C4 v0.6646: Linearity distributes before TrigReduce (47156 -> 21 leaves; LogByParts 35 s -> 0.9 s); tan-elem-9 0.04 s via the C1.2 probe. Left: the .m evaluator cost (substitute_scoping dominates Bronstein on cM-1-292; needs a per-node symbol summary in Expr -- a layout decision). Was: C4 slow tail, 50 cases over 1 s (FriCAS: none): Bronstein on cM 27, logxy 16, constk 12, tower2 12, lccontent 10, expcube 10; RT Tan/Tanh 8; Trager 3 timeouts (257 cA)
  - [ ] C5 special-function answers where Mathilda certifies (21 on 259); PMT kept as fallback (19 unique decisions); report FriCAS's 11 false "no" (Gaussian offsets) upstream
- [ ] Phase 2b: C transcendental Risch completeness -- F1-F4 done v0.6589; F5 flat-log certificate + F13 limited-integration marks v0.6590; F5 rest v0.6592 (named ansatz unknowns, decide-mode higher-monomial back-map; Log[a+u]/u, Log[u] Log[1+u] certified; 5 v0.6591 false certs fixed); F7 + F6 partly v0.6593 (RootSum log part, LogToReal complex wrong-0, decide skips Cherry, Cherry`Li Root-shift decline); F6 rest + F9 v0.6599 (flat ansatz skipped on a proof; RationalSpan + base RDE over algebraic constants, released false cert fixed); F12 v0.6599 (composite exp classes); F8 v0.6601 (RDE over a hypertangent field, real-tangent decision, Gaussian/tangent log-derivative generators -- a released false NoSolution); 5b v0.6601 (branch-safe li forms); next Phase 5 (theory notes E1/E2 first), F8/F9/F12, F13 marks at F7/F8. (BRONSTEIN_PLAN.md "Phase 2b"): ArcTan[u]^k non-elementary undecided + slow TrigToExp form (tasks/risch_arctan_nonelem/); triage docs/notes/RISCH_TRANSCENDENTAL_REVIEW.md (F1 WRONG: SolveAlways captures parameters in risch_singleext.c, unchecked by Integrate -- first)
- [ ] Phase 5: radical anywhere (brDField, transcendental Risch over algebraic base, RDE on a curve over a tower)
- [ ] Theory note docs/notes/bronstein_extensions.tex (E1–E6; LaTeX per user 2026-11-14), each adversarially reviewed — E6a–c written v0.6547, review pending
- [ ] Close-out

## Solve: exact exponential equations (v0.6577) — DONE

- [x] Exact log-linear stage over a coprime multiplicative basis (`src/solve/solve_explog.{c,h}`)
- [x] Domain-aware glue in `solveinv.c`: Reals real branch; Integers/Rationals by the decision polynomial; exact real members of affine families
- [x] Polynomial-in-one-generator kernel (`4^x - 3 2^x + 2`)
- [x] `reduce_zerodim.c`: Reals retry for families under ordering constraints; certified numeric side signs
- [x] Lower layer: `PossibleZeroQ[Log[n]]` false zero (n >= 43774); `C[1.0]` on inexact input; duplicate Reduce conjunct
- [x] `tests/test_solve_exponential.c` (~80 cases + back-substitution); `test_log_of_large_integer_nonzero`

**Review.** All 44 planned examples are correct. ctest -LE nightly: 695/695. Reduce corpus: 0/174 non-PASS.
Solve corpus: 120/130, identical on HEAD 7fd69ab (the 10 `T-log-*` residual failures are pre-existing, not from this change).
Deviation from the plan: Step 5 (a Reals backstop in builtin_solve calling `reduce_collapse_reals_families`) was dropped.
That helper assumes a family with a non-real period has its real member at C = 0, which is wrong for `(-2)^x == 4` (real root at C = 1).
It is replaced by the exact `Im[a] + Im[b] C == 0` selection inside the exponential stage.

## Open: possible heap overrun in Compile's OP_A_PUSH on a Bool accumulator (found 2026-11-19, unverified)

While surveying `src/compile/` for the LinkedList lowering: `OP_A_PUSH`
(`compile_vm.c`, ~:1667) writes 8 bytes per element (`((double*)data)[k] = ...`)
into an `NDT_BOOL` buffer, which `ct_elem_ndt` sizes at 1 byte per element.
NestWhileList/FixedPointList over a Bool accumulator passes `ct_is_elem` and could
reach it. Not yet reproduced; check under ASan with e.g.
`Compile[{{x, True|False}}, NestWhileList[Not, x, # &, 1, 100]]`.

## AppendTo on a plain List -- O(n) per call with a memory-bound constant (diagnosed 2026-11-19; option 1 DONE v0.6628: 225 s -> 1.57 s, option 2 not pursued)

`l = {}; Do[AppendTo[l, i], {i, 10^5}]` takes 225 s. Diagnosis (sample + decomposition at
n = 3x10^4, v0.6625):
- It is genuinely O(n^2) -- every AppendTo is `l = Append[l, e]` on an immutable List --
  not a hidden super-quadratic algorithm. Doubling ratios 3.7, 4.2, 5.1 come from the
  constant rising as the list leaves cache: ~15 ns/element at n = 8x10^3, ~45 ns at 10^5.
- Where the time goes per call: Append's copy (n pointer copies + n refcount bumps,
  each a cache miss on a scattered element node) and the free of the old list (n
  decrements) are ~90%; re-reading the rebound value (OwnValue Return-scan, re-walk)
  is ~3 ns/element (~10%).
- Fix options, cheapest first:
  1. AppendTo/PrependTo offer their result to the packer (pack_offer), as producers
     do: an all-machine-number list packs once it crosses the threshold and every later
     Append is ndstruct_append's memcpy (~0.1 ns/element). Still O(n) per call.
  2. Amortised O(1) in place: when the OwnValue node is a List with refcount 1 (only
     the symbol table holds it), grow its args array geometrically (a capacity field in
     the function struct's union slack, like the Association index) instead of copying;
     invalidate hash_cache, keep/recompute the GROUND stamp, tick the eval clock.
     Needs an audit of borrowed (non-refcounted) holders of OwnValue nodes.
  LinkedList + Push is the O(1) alternative available now (10^5 pushes: 0.025 s).

## Open (pre-existing, found 2026-11-20 during LinkedList phase 2): List Part is silent and wrong on spans

On a plain List, Mathilda emits no `Part::partw` / `Part::partd` / `Part::take`.
`{1,2}[[5]]` stays unevaluated with no message, so `Check` returns the wrong branch.
`{1,2}[[1;;5]]` gives `{}`, where the correct answer is `Part::take` and the call
left unevaluated. `First[{}]` emits no `First::nofirst`. The LinkedList Part
(part.c `ll_part`) already does all of this correctly, and its span validity rule
can be reused here: `3;;2` is `{}`, `3;;1` is an error. The fix belongs in
`expr_part` and `span_resolve`. Callers that rely on a silent NULL from `expr_part`
must keep it, so the messages have to be emitted at `builtin_part`, not in the
recursion.

## Open (pre-existing, found 2026-11-20 during LinkedList phase 4): List Insert/Delete wrong out of range (FIXED v0.6637); Take/Drop/Most/Rest/Join silent (open)

Two are wrong answers:
- `Insert[{1, 2}, x, 10]` gives `{1, 2, x}`. `insert_path` clamps the index, where the
  reference raises `Insert::ins` and leaves the call unevaluated.
- `Delete[{1, 2}, 5]` gives `{1, 2}`. `delete_path` returns a copy, where the reference
  raises `Delete::partw` and leaves the call unevaluated.

Silent but unevaluated, so `Check` takes the wrong branch:
- `Take[{1,2,3}, 5]`: no `Take::take`.
- `Drop[{1,2,3}, 5]`: no `Drop::drop`.
- `Most[{}]`: no `Most::nomost`.
- `Join[{1}, f[2]]`: no `Join::heads`.

The LinkedList versions in `src/linkedlist_struct.c` do all of these correctly, with the
same message texts. `ll_seq_resolve` holds the Take/Drop range rule, and
`resolve_paths` the Insert slot rule (`[1, len+1]`, `-1` after the last element). Both
can be reused.

## LinkedList phase 4 (v0.6632): copying heads -- DONE

Delivered: Take, Drop, Most, Rest, Reverse, Append, Prepend, Join, Insert, Delete,
ReplacePart, Map, Select and Listable threading, each giving a new LinkedList.
- Span copies for the structural heads.
- Packed-block streaming for the element-computing heads.
- A chunk-to-chunk threaded arm for machine reals through unary kernels, Plus and Times.
- Spec: data-structures.md, "Copying heads".
- Tests: test_linkedlist.c, phase 4.

Out of scope, documented:
- ReplacePart's positional forms (3 and 4 arguments) on a LinkedList.
- Index 0 rules on a LinkedList.

Phase 5 is done (v0.6634): Compile[] lowering, the undo log, and auto-compiled Do/While/For over global lists. docs/design/linkedlist.md §8 describes what was built.

## Open (pre-existing, found 2026-11-20): DifferentialForms corpus 228/236 -- 8 REGRESSED

`make check-differentialforms`: pair-tensor, pb-metric-polar, pb-metric-sph, tensor-lists, tensor-tt,
tensorproduct-XX, tensorproduct-lin and tensorproduct-sc leave `TensorProduct[...]` unevaluated.
`tensor-tt` fails the same way at 328dd6d96, before the LinkedList work, so it is older than that
work and is not the Insert/Delete fix (the package uses neither head). Not yet bisected further.

# Increment / AddTo on an Association key (2026-11-24)

- [ ] **ASSOC-INC-1.** `a = <|"x" -> 0|>; a["x"]++` emits `Increment::rvalue` and leaves `a` unchanged; `a["x"] += 2`
      likewise (`AddTo::rvalue`). `b[[1]]++` on a List works. The reference language accepts both on an
      Association key (the key is an lvalue as in `a["x"] = 1`). Found building benchmark 262; the generator
      counts in a List instead.

## Session close 2026-11-28 (uncommitted on main, tests: full unit tier 757/757 before the Expand fix; agent's run 758/758 after)
- [x] Simplify radical function-field normal form + Together/Cancel radical kernels (nfrat_radical_normal_form, simplify_radical_field.patch) -- merged, changelog written, version not bumped
- [x] Expand at builtin depth > 1 returns its subject instead of Overflow[] (Simplify Indeterminate on G-s7-cbrt-symmetric-001 derivative) -- merged, changelog written
- [x] GG vs Trager comparison PDF: benchmarks/265-goursat-stress/report/goursat_vs_trager.pdf (tools/goursat/compare_pdf.py; goursat_stress.py now writes results/<date>-partial.json)
- [x] Committed v0.6766 (Simplify, Expand) and v0.6767 (GG parity + C GoursatAlgebraic deleted, stage 17 = GeneralisedGoursat)
- [ ] Parity agent (worktree .claude/worktrees/agent-ab7cbff3263473d82) was mid-run at session close: k-family, cbrt third-kind speed, slow declines of (2+x)/((1+x+x^2)(2+x^3)^(1/3)) and (1-x^3)^(1/3)/(2+x). DONE: gg_parity.patch final (bench 265 verified 874->918, wrong 0, timeouts 32->10; k-family + cbrt third-kind close). Dry-run applies cleanly on main over the Simplify changes; merge, rerun ctest + bench 265, add CHANGELOG_SNIPPET.md
- [ ] 112 GG answers UNVERIFIED (PZQ undecided) in benchmark 265 -- PZQ gaps to fix
- [ ] Simplify of the G-s7-cbrt-symmetric-001 derivative takes 19.5 s in simp_simp_trig_rational (no trig present: Sqrt[3] as generator)

## Permanent (2026-12-04, v0.6988)
- [x] `src/linalg/permanent.c`: four methods (MemoizedExpansion, MixedCoefficient, Ryser, Glynn) on one ring interface; Automatic cost-model cascade
- [x] Families: machine real (specialised, shared by List/packed/NDArray/Compile), machine complex, MPFR, exact (CRT / GMP), Z/p, number field (flint_qqbar_alg_apply), symbolic (expanded as formed)
- [x] Registration: SYM_Permanent, attr, arity (options checked), Options, docstring, AWARE, ND_REDS, SparseArray GATE_DENSE
- [x] tests/test_permanent.c (definition oracle, all families x methods, moduli, surfaces, messages, timeouts, ledger leaks) -- passes
- [x] Docs: linear-algebra.md § Permanent, changelog 2026-11-30
- [ ] Benchmark vs FriCAS / AXIOM / numpy+scipy+sympy / Maxima / PARI (benchmarks/270-permanent), then tune

**Review.** All reference examples reproduce. The 40-digit Hilbert 10x10 takes 0.4-0.8 ms per method (reference 12-139 ms); the 18x18 matrix mod 47 takes 22 ms (reference 3.2 s). Two fixes found by the suite: the memo methods' shared subresults blew up when expanded only at the end (now expanded as formed), and an expr_to_mpz-on-initialised-mpz leak.

## NIntegrate improvement campaign (review 2026-12-05, v0.7005)

Full findings and rationale: docs/design/nintegrate_review.md. Battery + perf data: tests/data/nintegrate_review/.

- [x] P0 (v0.7006: nint_battery_tests, 358 cases, ratchet) Promote the 219-case battery (mpmath refs, required digits, expected message class) to a nightly ctest
- [x] P3.1 (v0.7006: 77 -> 7.8 us) Per-call overhead: drop mth_cpu_seconds() from ni_osc_scan (nint.c:1948), skip probe for symbolically non-oscillatory integrands, lazy piecewise buffers -- 66 us -> <15 us
- [x] P2.1 (v0.7010) Options: accept Compiled; implement EvaluationMonitor; unknown option -> ::optx; PrecisionGoal clamp warns; Exclusions -> Automatic|None
- [x] P2.2 (v0.7010) Messages: ncvb / slwcon / eincr / maxp (all engines) / izero / nlim / itraw; ni_run_pv propagates status
- [x] P1.1 (v0.7011) Narrow peaks: real MinRecursion (2^m initial panels) + ::izero; recentre infinite-range transforms (D13, F04, F08, I10)
- [x] P1.2 (v0.7008: exact breakpoints up to 4-D, RQMC above) Constant-box Boole/UnitStep 2-5D -> Piecewise/dependent-bound rewrite, not QMC (H10, H26, J13, J24, H20)
- [x] P1.3 (v0.7008) d>=6: Genz-Malik while 2^d fits MaxPoints; randomised QMC with replica error + warning above (H08 -> 9.5)
- [x] P1.4 (v0.7009) WorkingPrecision on contour/ray/PV/MC in MPFR or ::precw (I41)
- [x] P1.5 (v0.7010/v0.7011) Precision of the result tagged from the error estimate (I04, I42 overstated at WP30)
- [x] P1.6 (v0.7011) Sin[Exp[x]] on [0,Inf) hang: eval budget on half-line osc cascade + monotone phase substitution
- [x] P3.2 (v0.7008) In-C iterated driver for variable bounds (compile integrand + bounds once) -- triangle 26x, tetrahedron 98x vs scipy
- [x] P3.3 (v0.7008) Infinite multi-D: map to unit box + Genz-Malik, cache DE nodes -- R^3 1/(1+r^2)^2 < 1 s (SIAM100 D8, C6)
- [x] P3.4 (v0.7011) x^-0.9: 8727 samples / 8 digits vs QAGS 231 / 13.7 -- find the extrapolation restart
- [x] P3.5 (v0.7011: QK21 tried and rejected (silently wrong on Cos[10^4 x^2]); forced-bisection cost cut) Smooth 1-D: GK21 (or reference-default 11-pt) without forced bisection
- [x] P2.3 (v0.7008/v0.7009; SymbolicPreprocessing/UnitCubeRescaling -> W6) Methods: alias DoubleExponentialOscillatory->oscde, ExtrapolatingOscillatory->oscint; ClenshawCurtisRule, LobattoKronrodRule, GaussKronrodRule "Points", LocalAdaptive, real AdaptiveMonteCarlo, MultiPeriodic, DuffyCoordinates, SingularityHandler, MaxErrorIncreases
- [x] P4.1 (v0.7007) Region integration: {x,..} in Rectangle/Cuboid/Disk/Ball/Triangle/Simplex/Polygon/ImplicitRegion/ParametricRegion/Circle/Sphere/Line/RegionUnion/MeshRegion
- [x] P4.2 (v0.7011) Preprocessing: Floor/Ceiling/Round/Mod/FractionalPart breakpoints; EvenOddSubdivision; machine piecewise split independent of USE_MPFR
- [x] P4.3 (v0.7011) Algebraic endpoint/interior singularities to full machine accuracy (B03, B05, B09, C10)
- [x] P4.4 (partial v0.7008: separable WP boxes full precision, MC/lattice precw; non-separable MPFR cubature still the slow iterated path) MPFR cubature sums (lift 12-digit cap), MPFR Monte Carlo
- [x] P5 (v0.7006: 10 files + NiContext; warn-when-cap-binds left to W1-W3) Split nint.c (6.9k lines) by responsibility; NiContext replaces mutable globals; dedupe walkers / MPFR tail; named caps that warn when they bind

**Review (2026-12-05, v0.7006-v0.7012).**

- **Workers.** Seven worker branches in total: two in stage 1, then W1–W5, then W6.
- **Battery.** Known failures went from 131 to 1. The one left is Q07 (8-D QMC); it warns honestly and gives 3.9 digits.
- **Shootout 271** (v0.7012, all columns):
  - 101/101 cases acceptable, against 75/89 at the baseline;
  - 0 bad answers with no message;
  - geometric-mean time vs scipy 0.67× (was 6.6×); vs the comparison kernel 0.028×, Maxima 0.0087×, mpmath 0.012×.
- **Unit tier.** 796/796 pass. The first full run found three cross-module regressions that no NIntegrate suite saw; all are fixed in v0.7012:
  - hypergeopfq at WP 40: an inexact far end;
  - fem: an extrapolating region;
  - a FLINT-pool leak tripwire.
- **Nightly tier.** 4 failures, all identical at a v0.7005 build, so none comes from the campaign:
  - `solve_corpus` (5 log-equation cases);
  - `roach_corpus` (R08-03, R08-05);
  - `mathar_indefinite` (1 NONNUMERIC);
  - `bench_pack` (`user f[v_]` at 3.7×, from the v0.7005 JIT).
- **Follow-ups.**
  - X03: `Exp[I x^2]` on [0, ∞) takes 175 ms and gives 9.4 digits with no message. The phase substitution `u = x^2` is not applied to complex exponentials.
  - A non-separable `WorkingPrecision` cubature still uses the slow iterated MPFR path: `1/(1+x+y+z)` at WP 30 takes about 12 s.
  - The divergence check costs about 60 µs on oscillatory half lines.
  - H02 (6-D `Cos`) takes 194 ms for 10 digits.

## GroebnerBasis follow-ups from benchmark 272 (2026-12-05)

Approved by the user after the 272 study (benchmarks/272-groebner-sympy-thread).

- [x] G1 (v0.7014: overdetermined -> straight to F4; mq20 129 s -> 1.05 s; F5 polls inside batches) GF(2)/GF(p) `Automatic` cliff: mq18/mq20 take 121-154 s in the F5 hybrid vs 1.4 s with F4 (inputs before field equations). Fix the input order / hand-over, and the ~4 s `TimeConstrained` overshoot in the F5 matrix route. Repro: benchmarks/272-groebner-sympy-thread/gf2_hybrid_repro.m
- [x] G2 (v0.7013) Opt-in unproven lift over Q: `Method -> {m, "Certify" -> False}`; grevlex 53x -> 4.8x grobx default, all 29 rows equal certified.
- [ ] G3 Close the gap to grobx's default on every benchmark-272 row (one thread). Gate for every step: identical bases to the previous build on the full 272 set + the Groebner differential fuzz; no regression > 10% on any 272 row; `make check-c99 check-messages`; full `ctest -LE nightly` before closing.
  - [x] G3.0 Profile: phase split (row construction / symbolic preprocessing / sparse reduce / dense reduce / output build / Expr conversion) on katsura-11, eco-12, cyclic-8, noon-8 mod 65521 and reimer-6/katsura-9 over Q (unproven). Written to docs/notes/groebner_review.md §9 (§8 was taken); instrument: MATHILDA_GB_PROFILE=1/2/3 (src/poly/gb_prof.h). Ranking: G3.4 (Q, ~x2), G3.1 (~x1.3), G3.5 widened to the output path (30-42 % of katsura-11/noon-8 mod p), new G3.8, G3.3 (cyclic), G3.2, G3.6, G3.7.
  - [x] G3.8 (new, from G3.0) F5's final interreduction as one F4-style matrix (shared by F4: f4_finish): phase ÷11 on eco-12 mod p (1.84 s -> 0.17 s, call 4.36 -> 2.68 s), ÷5.4 on eco-11 over Q (call 4.65 -> 3.61 s); identical bases on every 272 row + fuzz; review §9.7.
  - [x] G3.1 (packed lanes 8 -> 16 -> 64 bits, widened in place; products x1.5-1.7 on katsura/eco mod p, katsura-11 mod p 5.17 -> 4.43 s, eco-12 1.92 -> 1.68 s; noon-8 level; identical bases on every 272 row + fuzz; review §9.10) Packed monomials in gb_mons.h: 8/16-bit exponent lanes with total degree lane, restart in the wider format on overflow; additive hash (hash(m1 m2) = hash(m1)+hash(m2)); divisibility bitmask; product = word adds, equality = word compares.
  - [x] G3.2 (exact rows kept by (element, multiplier) and read back, matrices unchanged: katsura-11 mod p products 77.6 M -> 30.4 M, 4.25 -> 3.79 s, eco-12 x1.09, katsura-10 x1.08, F4 keeps on the second build; F4 duplicate S-row check O(1); Faugere's Simplify with reduced rows built for F4 and F5 and dropped -- fill-in, e.g. "F4" katsura-10 rows 71.8k -> 37.8k but entries 11.8M -> 27.1M, 2.06 -> 4.57 s; identical bases on every 272 row + fuzz; review §9.12) Row reuse (Simplify): reuse t'.f' from earlier rounds for the same (element, multiplier); measure matrix sizes against msolve.
  - [x] G3.3 (delayed reduction for p < 2^26, dense AVX2 tails on F4's reducer rows for p < 2^31; cyclic-8 mod p 1.97 -> 1.51 s (sparse phase ÷1.6), "F4" katsura-11 25.8 -> 19.1 s, mq20 ×1.16, F5 rows ×1.03-1.08, Q level (31-bit primes keep the borrow kernel); identical bases on every 272 row + extra primes + fuzz; review §9.11) Reduction kernel for p < 2^31: delayed reduction in 64-bit accumulators over the sparse part, AVX2 beyond the dense D block.
  - [x] G3.4 Q: learn-and-replay trace (pairs, rows, pivot structure at the first prime; replay at the rest, relearn on mismatch); 31-bit primes on the fast kernel; reconstruction checked on sampled coefficients before the full basis. Result: F4 trace learned at the third image (after two 62-bit Automatic images, only when the basis is not settled), confirmed by a second prime, replayed at 31-bit primes; element-wise reconstruction with a sample gate; no direct run before the unproven lift. Unproven Q grevlex x1.82 on the nine large rows (0.63 geo-mean over 22; vs grobx 5.6x -> 3.5x), certified 0.96, all bases identical; docs/notes/groebner_review.md §9.7.
  - [x] G3.5 Small-input overhead / output path: one packed key per term and no confirming expr_compare sort, sequential term pass, shared stamp, exact GBPoly reservations, expanded inputs skip Expand. Output phase ÷2.3-2.7 (katsura-11 1.51 -> 0.57 s), input ÷3-4; noon-8 mod p x1.24, cyclic-5 mod p x1.30; identical FullForm on all 272 rows (groebner_review.md §9.7). Q direct run and a word-coefficient GF(p) output left open.
  - [x] G3.6 (bit rows + M4RI at every p = 2; boolean engine on variable bitsets when every used variable's field equation is an input; mq20 x11.8, mq18 x10.5, mq16 x6 (mq20 ~0.08 s quiet vs grobx 0.042), general rows mod 2 faster too (cyclic-8 x1.8); identical bases on every 272 GF(2) row + 22 families mod 2 + 40 other-prime + 32 Q rows, fuzz 5,876 vs Buchberger; review §9.13) GF(2): dedicated boolean engine (square-free monomials as variable bitsets once the field equations are in, 64 coefficients per word rows, M4RI-style elimination).
  - [x] G3.7 (Faugere-Mou shape-position FGLM mod p, src/poly/gb_fglm_sparse.c, exact (taken only when Berlekamp-Massey proves degree D), dense fallback now on sparse matrices; katsura-7 and eco-8 Lex mod p x2.8 (FGLM ÷10 / ÷4.6), Q Lex rows 3-19 %, noon-5 x1.2 (not in shape position: the x2.7 estimate cannot apply); identical bases on every 272 Lex row at 65521/2^31/7/3/Q/unproven + elimination + 3,750-system fuzz; review §9.14) Lex: sparse FGLM for shape position (after G3.1-G3.4 move the DRL side).
  - Rerun benchmark 272 after each step; record in its README Runs section.

## GroebnerBasis G4: profiling round against grobx (2026-12-28)

Profiled the 273 corpus outliers and the 272 large rows (MATHILDA_GB_PROFILE, `sample`). Gate per step: same `Hash` of every basis as the previous build on the 202 corpus instances below 0.5 s published grobx time, the differential fuzz (gfp 1-6, dense 1-3, q 1-2 against the old binary), the Groebner suites, then the full unit tier.
- [x] G4.1 F5 -> final interreduction in F5's own table (gb_f4_reduce_table): katsura-10 mod p x1.25, eco-11 x1.29.
- [x] G4.2 F4 pair update (f4_update): unpacked leading monomials, OR masks, survivors-only chain test, counting sort, coprime candidates not formed (divr marks), contiguous pair masks for criterion B: sat-pret60-25 mod p 0.30 -> 0.063 s.
- [x] G4.3 Sparse heap reduction for very sparse F4 matrices, filled-in rows back to the dense scan (GB_SPARSE_K = 32): brent-232 mod p 0.45 -> 0.13 s.
- [x] G4.4 Exact engine gf_update (survivors-only), unit stops gf_run: sat-pret60-25 over Q 2.3 -> 0.63 s, brent-223 over Q 3.2 -> 1.3 s.
- [x] G4.5 F5 syzygy masks contiguous + move-to-front, contiguous leading-monomial masks in f5_divisors, tagged hash slots in gb_mons.h: noon-8 mod p x1.4.
- [x] G4.6 gf_pick as a heap with lazy deletion (the exact engine's pick was a linear scan: most of brent-223's fallback), coprime candidates not formed in gf_update, mask filter in gf_divisor: brent-223 over Q 1.25 -> 0.55 s, sat-pret60-25 over Q 0.57 -> 0.24 s.
- [x] G4.7 f4_update_sparse above 24 variables (tests on the leading monomials' supports; MATHILDA_GB_SPARSE_UPDATE_NV=0 forces it, fuzz 0 mismatches that way): bivium-112 mod 2 0.32 -> 0.12 s.
- [x] G4.8 Mod 2: bit rows only when the reducer rows average at least 1/256 of the columns: sr-12..15 x1.7-2.2 (sr-15 12.3 -> 5.5 s), the mq/hfe/mqbool rows level.
- [x] Measured and dropped: Automatic engine at 31-bit primes instead of F4 trace replays for the unproven Q lift (katsura-9 3.5 -> 5.8 s, cyclic-7 1.5 -> 3.5 s: the replays win).
- [ ] Open: Q certified is certificate (a) (S-pairs over Z by quasidivrem): 65-94 % of katsura-8, eco-8, reimer-5, FourBodyProblem; level with grobx checker=0, far from grobx's probabilistic default. Large F5 rows: output path (GBPoly mpq per term, Expr build) is ~20 % of katsura-11 mod p; the reduction itself (98.5 M entries) is the rest of the gap.

## GroebnerBasis G5: towards parity with grobx (2026-12-29)

User goal: another optimisation round, parity with grobx, lowest-hanging fruit of G3/G4 first.
Re-profiled at v0.7541 (`MATHILDA_GB_PROFILE=1`, one thread, machine loaded by the gate runs):
- katsura-11 mod p 4.33 s: output path 19 % (Expr build 12.0, GBPoly conversion 4.9, engine <-> nmod_mpoly 2.3); F5 sparse reduction 34 %; monomial products 16 %; symbolic other 9.5 %; assembly 8 %; pairs 6 %.
- noon-8 mod p 0.77 s: output path 32 % (20.3 + 7.9 + 4.4); F5 pairs/criteria 20 % (f5_add's candidate loop); reducer search 14 % (f5_divisors).
- eco-12 mod p 1.75 s: output 15 %; reduction 19 %; pairs 13 %; symbolic 31 %.
- cyclic-8 mod p 1.86 s: F4 sparse reduction 57 %, D block 10 %.
- katsura-9 Q unproven 2.35 s: reduction 55 %, rational reconstruction 14 %, CRT 6 %.
- Q certified katsura-7 / eco-8 / reimer-5 / cyclic-6: certificate (a) 91 / 76 / 70 / 51 %.
Ranking: G5.1 (output, cheap, 15-30 % of the large F5 rows), G5.2 (F5 criteria on many-element bases), G5.3 (engine table straight to words), G5.4 (Q reconstruction), then the kernels and certificate (a).
Gate per step: same `Hash` as the previous build on the 347 corpus-273 instances below 0.5 s published grobx time (301 finish in 60 s) and every 272 row; fuzz_gfp 1-6, fuzz_dense 1-3, fuzz_q 1-2 vs the old binary; Groebner ctest suites; no 272 row > 10 % slower; check-c99, check-messages; no-FLINT compile; full `ctest -LE nightly` before the final commit.
- [x] G5.1 (v0.7544: katsura-11 mod p output 590 -> 485 ms, conversion 250 -> 92 ms; noon-8 x1.14, eco-12 x1.05; 287 corpus hashes + fuzz identical) Word-coefficient GF(p) output: `gb_flint_buchberger_mod_words` returns a `GBWordBasis` (exponent rows + machine coefficients, three allocations) from the GF(p) engine route and Lex FGLM, built straight into canonical Expr (`GbTermsView`), one shared Integer node per residue when the basis has >= p terms (p <= 2^20). `MATHILDA_GB_WORD_OUT=off` A/B.
- [x] G5.2 (v0.7545: noon-8 mod p 0.532 -> 0.468 s, katsura-10 x1.10, eco-12 x1.07, katsura-11 x1.05, katsura-9 Q unproven x1.06; hashes + fuzz identical) F5 candidate pairs: one multiple when the indices differ, raw-vector syzygy test before packing, candidate mask by lookup (local to F5: in gb_mons.h it slowed Gonnet-83's reducer search by a third); Q reconstruction from the tail. Measured and dropped: f5_divisors scanning eight masks at a time (slower on 18 variables, level on noon-8); F5 reducer = shortest regular row (katsura-11 columns 288k -> 400k, slower).
  - Full unit tier at v0.7545 (worktree build): 1027/1033; the 6 failures (reduce_tests Log[2 t] - Log[x + t], lean_golden_tests #247 Solve returns the pole x -> 1, trager_presentation_tests :253, adversarial_regressions_tests :186, deriv_tests D[Sum[x^k/k, {k, 1, x}], x], integration_shootout_harness_tests not built) fail identically in the main checkout's own pre-G5 build. Open, not Groebner.
  - Found: Random1-p0 over Q (60 s timeout) segfaulted once in ~25 runs at process exit, in FLINT's _fmpz_cleanup -> mpz_clear(NULL) (atexit after a timed-out lift); not reproduced in 24 more runs, independent of the G5 code (the run touches only gf_rr_poly). Open.
- [ ] G5.3 Engine table straight into the word basis (skip nmod_mpoly on the DRL route).
- [ ] G5.4 Q unproven: rational reconstruction and CRT (20 % of katsura-9).
- [ ] G5.5 Reduction kernel: F5 rows (katsura-11 34 %), F4 sparse phase (cyclic-8 57 %).
- [ ] G5.6 Q certified: certificate (a).

## Pinned Integrate methods that still reach the Automatic cascade (audit 2026-12-07, after v0.7023)

Trager, TragerKauers, Bertrand, Bronstein, GeneralisedGoursat and Roach are clean (`Integrate`PinnedCascadeCount[]` stays 0). The others, from the audit (file:line at v0.7023; a = the method's own recursion, b = hand-off to other stages, c = rational/polynomial sub-integral that could take `Method -> "BronsteinRational"` when pinned):
- [ ] c: LinearRadicals (integrate_linrad.c:124), QuadraticRadicals (integrate_quadrad.c:148), LinearRatioRadicals (integrate_linratiorad.c:141), ChebychevAlgebraic (integrate_chebychev.c:151), Weierstrass (integrate_jeffrey.c:143), RischTranscendental trig front end (risch_trig_frontend.c:551, :783), PolyLogLadder (PolyLogLadder.m:92, :444, :446, :587, :639), ParallelMixedTower/Special (ParallelMixed.m:2076), Undefined (integrate_unknown.c:354 via :534).
- [ ] b: RischTranscendental remainders (risch_singleext.c:638, risch_field_integrate.c:2632), Undefined residual_integral (integrate_unknown.c:441, :450), Residue sign probe (integrate_residue.c:4438), MeijerConv boundary probe (MeijerConvolution.m:196).
- [ ] a (decide: Automatic or the same pinned method inside?): DerivativeDivides (integrate_derivdivides.c:212), PolyLogLadder (:302, :373, :395, :577), Holonomic (Holonomic.m:196), Undefined (:605), NewtonLeibniz (integrate_newton_leibniz.c:1553), LineIntegral (integrate_line.c:639), DiffUnderInt, Symmetry, King, Piecewise.
- Note: an inner Automatic call made under a pinned top-level call runs without the TimeConstraint budget (integrate.c arms it only for Automatic or an explicit TimeConstraint).
- [ ] Bronstein presentation, pinned: `Sqrt[x] + Sqrt[Tan[x]]` (support split) now answers with complex constants, `Sqrt[a + Log[x]]/x` in expanded form; the real ArcTan/Log and compact forms came from the cascade's Euler substitution that a pinned call no longer borrows (v0.7023). A real-form / factored presentation step in brHTPresent and the kernel substitution would restore them in-method.

# Trager adversarial review, round 4 (2026-12-15, at v0.7282)

Report: docs/notes/TRAGER_ADVERSARIAL_R4.md. ~740 probes, 0 wrong answers, 0 false certificates;
the completeness claim does not yet hold (internal failures, hangs, declines inside the class).
- [x] W1 (815cf3004) caches keyed by the reduced curve: generalClassNumberMemo / generalRationalModel / generalTuitmanBound (R4-D01; session-order test)
- [x] W2 (815cf3004; also caught a false certificate: a radical of x beside y in TragerIntegrateCurve, now declined) self-checking certificates: holomorphic residual asserts regularity (Pipeline.m:390, GeneralPipeline.m:628/750); exact RootSum verifier (Pipeline.m:765); assert "f" in generalOrderModPGiven
- [x] W3 (C01, C02, C04, D03, A01 fixed; D02 fixed v0.7296: components once over Q(s) -- genericComponentAnswer -- plus the Q(params) residue-generator leak and the complex-component Root spelling; open: RootSum of degree >= 3 over Q(s)) one constant-aware decision core: trace certificate + general fallback with constants (R4-C01, C02, C04); K0 over the curve's own constants (D02); fieldOfRoot norm route (D03); linear conjugate components (A01); count budget declines in the ratchet
- [x] W4 (E01 fixed: whole-curve route when >= 2 components have irrational residues, 20-300x faster, 3-300x smaller; E02 (n = 2, one component) measured, left to the W7 merge pass) log part on the whole curve, not per component a_i y^i (R4-E01, E02); trace certificate after the constructive attempt
- [x] W5 (B01, B02, C03, C06 fixed; C05 by narrowing the claim) front end: multiplicative radical basis with locally constant roots of unity (R4-B01, B02); xPowerReduce from gcd of exponents (C03); Root[p(x,#),k] as a curve (C06); TragerIntegrate reaches the general engine (C05)
- [ ] W6 (open: A02 measured -- nfrat.c number-field inversions in the rational integrator, not Trager; A03-A05, C07, D04 not reached) cost cliffs: rational integrator on repeated residue factor (A02); order-1 generator (A03); complexStretchForm (A04); C07 axes
- [ ] W7 (E04 fixed; M1: E08 canonical logands, E05 squares/ArcTanh mod curve, E02 n = 2 whole-curve gate (wholeCurveGate2Q, positive genus), E06's constant denominators fixed; the rest open, recorded) presentation: arcTanhPair N+D=0 guard (E04); shared real root (E03); ArcTanh mod curve (E05); tidy inside arguments (E06); two-step lookahead (E07); continuous algebraic part (B03); merge RootSum families; welz regression
- [ ] W8 (Power::infy / Infinity::indet leak fixed: King's rule probe; the Newton-Leibniz declines open, analysed) definite integrals (R4-B04); W9 (recorded: TRAGER_PARAMETERS.md section 34) parameters / Pi+E (R4-C08)
- [x] tests/test_trager_adversarial_r4.c from the reproducers (groups d01 hardening c01 c02 c04 d03 a01 e01 c03 b01 c06 e04 b04)

### Review (R4 round, 2026-12-15)
- Soundness: no wrong answer or false certificate was found in the reproducers; one false
  certificate was found by the new holomorphy assertion (TragerIntegrateCurve on an integrand that
  is not a function on the curve) and closed. Every NonElementary "holomorphic" certificate now
  checks itself; the curve entry's RootSum verifier is exact up to degree 6.
- Completeness: D01, C01-C06, A01, D03, B01, B02, E01, E04 fixed with tests; D02 in part.
- Lessons: (1) a memo keyed by spelling is a session-dependence bug whenever the meaning depends on
  dynamic state (the constant field); (2) substituting a constant c -> gamma(x, y) into a PRESENTED
  answer is unsound across complex conjugates (radicals of c do not follow c): integrate over Q(s)
  generically instead; (3) a routing change measured on its target family must also be measured
  against the form suites before it is gated (the first W4 gate broke 14 suites for no gain).


# Trager adversarial review, round 5 (2026-12-16/17, at v0.7298)

Report: docs/notes/TRAGER_ADVERSARIAL_R5.md. ~720 probes over the v0.7296-v0.7298 routes (Q(s)
components, kLCM mod mu, Tuitman over K); 0 wrong answers, 0 false certificates.
- [x] W1 v0.7299 (1747ce8c2) D01 regression, A01/A02/A05/A08 Q(s) route, C01-C03 K-path memo and entry
- [x] W2 v0.7300 (0f2c1c9a9) B01-B03 rc over GF(p) maps constants before cancelling; B04/D03 message leak
- [x] v0.7301 (a1a5de1ca) A03 Root constants in the curve, A04 integrand constant factors; canonical log coefficients
- [x] v0.7302 (52078f185) Q(i) residue fields (B04, B05, B06, D03); components spelled outside their field (D02, D05); residue resultant by interpolation
- [x] v0.7303 (a1faf762a) A04 variant: integrand constants that split the curve (component idempotents); D07 closed; "degrees" explained
- [x] v0.7304 (325d8b992) FLINT`PolynomialFieldResultant, multimodular over Q(theta): D04
- [x] v0.7305 (39997bc28) B07: basis divisors divided by their ramification factor; content-free logands
- [x] v0.7306 (8e97b40de) B07: rational residues under radical constants in the constant field
- [x] Confirming sweep at v0.7306: 367 probe files, no regression, no failed check, no false certificate (report, Verdict)
- [ ] Open, cost only: 11 B probes time out (both runs); A b20-8 ~100 s; D06 (diagnostic switch off)
- [ ] Open, form: A04 variant gives two logs where one would do; A07/A08 answer sizes

### Review (R5 round)
- Soundness held throughout: every fix was a cost, failure or form fix; no answer changed except in form.
- Lessons: (1) a field that does not contain the data's constants (Q for rational residues beside
  2^(1/3); Q[t]/(q) for a Gaussian q) silently disables the native kernels -- the cost shows up far
  away (a principal-generator decline, 67 s); check the field before optimising the kernel;
  (2) post-processing a coefficient must precede the numeric guard, never follow it (a wrong answer
  the R4 suite caught); (3) a pre-pass that misses must cost nothing: pick its only candidate from an
  invariant (norm degrees), not by search (53 s -> 0.6 s).


# Signal processing: at least as fast as scipy (2026-12-25, from v0.7416)

Plan: ~/.claude/plans/let-s-plan-the-implementation-indexed-cascade-*.md. Survey: ~30 rows slower.
- [x] A  benchmark 279 covers every head with a scipy/numpy twin (101 cases, min of 7)
- [x] B  shared adapter overhead (RecurrenceFilter order 1: 7.0 ms vs ~1.3 ms kernel) v0.7417
- [x] D3 lifted (user, 2026-12-25): packed arrays inside List/Rule/RuleDelayed/Association;
         status byte through containers only; nested gate skips held args; C-boundary flag
- [x] C  algorithmic: DPSS ratios, ShortTimeFourier (via D3), Distance sort, packed bases,
         PolynomialDeconvolve, 2-D ListConvolve, SavitzkyGolayMatrix  (v0.7418-v0.7419)
- [x] D  per-call: Downsample/Upsample, MeanFilter, MedianFilter, LTI models in C (v0.7420),
         prewarped designs + notch models (v0.7421), FIR engine (v0.7422)
- [ ] E  still slower than scipy at v0.7422 (15 of 101 rows, all checks agree):
         SignalPeaks variants (boxed {pos, value} pairs kept per user: ~55-60 ms floor of
         malloc/free for 2.4e5 pairs vs scipy's index array 6 ms); StateSpaceModel[tf] 7x and
         TransferFunctionModel[{"Residues",..}] 4.7x (package algebra; a C path must reproduce
         the package's exact/inexact entries); PeakProminences/PeakWidths 1.2-1.3x (scipy's
         loop; a two-pass split measured slower and was reverted); remez 1.33x; medfilt2d 1.25x;
         freqz 1e5 1.15x; the rest within noise (sos2tf, np.roots, mean/medfilt 1-D)
- [ ] F  re-run 17; FindPeaks docstring fixed (v0.7421; scipy options live in SignalPeaks)


# Bronstein's full algorithm (2026-12-31, from v0.7639)

Plan and progress log: `src/internal/bronstein/BRONSTEIN_PLAN.md`, section "2026-12-31 — Bronstein's full
algorithm". Scope (user): algebraic functions at any level, constants incl. symbolic parameters, always in
the Automatic cascade.
- [x] 0 theory note restored; spikes (basis/HNF/generator and Puiseux over k)
- [x] 1 differential field + curve layer (DField.m, factorisation over k, Round 2 over Fn+ext, record derivation)
- [x] 2 normal places: Hermite + resultant criterion; cascade gate
- [x] 3 Puiseux places over k
- [x] 4 Theorem 1 over transcendental k
- [x] 5 Theorem 2: parametric Risch DE on a general curve
- [x] 6 full recursion (mid-tower, radicals in kernels)
- [ ] 7 constants: number fields, I, parameters
- [ ] 8 hardening, benchmarks, book

## Bronstein campaign II: close the ratchet, native tangents (2027-01-02)

Plan: `src/internal/bronstein/BRONSTEIN_PLAN.md`, section "2027-01-02 -- Campaign II".
Start: 68 throwUnimplemented sites (94 places), 26 uncertain C Risch DE paths.

- [~] Phase 0 (v0.7758 witness gate + c2 families done): witness format + `Bronstein`CheckCertificate` (Witness.m), wired at the Integrate boundary; stress families per constant-field kind; baseline timings of 256/257/260/264 + hunts
- [~] Phase 1: Ch. 7 in C -- part 1 done v0.7761 (linear cancellation, LimitedIntegrate as parametric RDE, Risch`LimitedIntegrate, private rm* symbols); part 2 v0.7764 (parametric hypertangent top, CancelTan over towers by Lemma T22.1, false certificate of v0.7761 on Tan tops with b = 0 fixed); part 3 v0.7765 (li bottom coefficient by Lemma T23.1, CancelTan over sqrt(-1) in k by the CRT route, Lemma T22.2); part 4 v0.7766, v0.7768 (li use-after-free; m-term new-log fold, Lemma T24.1; RootSum/ArcTanh false certificates); Phase 3 step 1 v0.7769 (transcendental constants under Schanuel, Lemma T25.1); next: Phase 3 step 2 (algebraic constants beside parameters: the base RDE exact mode over Q(i)(theta)(params)); follow-ups: (a) [fixed v0.7766: the blow-up was a use-after-free in rt_li_pinned_c] li-over-Tan memory blow-up; (b) hang that ignores TimeConstrained (diagnosed 2027-01-02: a three-variable PolynomialGCD inside Together, poly_gcd_internal/poly_content with coefficient growth; poly.c never polls the deadline and the SIGPROF backstop does not fire there, so look for an AbortProtect or async-defer region around Together): Risch`LimitedIntegrate over {Tan[x], Log[x]} with complex coefficients, y0=(2 I + (x + 2 I) Log[x] - 3 I x Log[x]^3)/(1+Log[x]^2)^2, gs={(1+3 I) + (-I - 3 Tan[x]) Log[x]^3 - 2 I Log[x]^4}, cs={-2}, g0 = D[y0] + cs.gs; brParamIntegrate (LimitedIntegrate.m) on the C parametric RDE (needs the full solution space, not one solution), the bottom coefficient over a level not directly below (Log[x] Erf[1 + x], li over a lower log)
- [ ] Phase 2: dependent towers (re-base, offsets, Liouvillian elimination), tangent structure theorem (risch_tan_structure.c), .m logrel/exprel/reducible-log/dependent-*
- [ ] Phase 3: constant fields -- Constants.m normaliser, transcendental constants under Schanuel, params + Q(i)/radical constants
- [ ] Phase 4: general engine -- torsion over algebraic k (Lemma G-spec-alg first), residue fields > 24 by RootSum/orbits, pld retry, DField sample/branch, tangents in DField
- [ ] Phase 5: special places -- E5 multi-ramified, E6e weights, handoff sites to the general engine, BaseTower I2/OL3/OL5
- [ ] Phase 6: native Sin/Cos (half-angle), ArcTan/ArcSin as primitive monomials, real continuous presentation
- [ ] Phase 7: adversarial reviews, performance (G5-1, G5-3, 21 s trig, 9287 leaves), shootout re-run, book, lessons; both BASELINEs empty

## Binary expression format, MX (2027-01-02)

Design: `docs/design/mx_format.md`.
- [x] codec: atoms, functions, strings, big numbers, sharing
- [x] arrays, SparseArray, LinkedList, PVector, CompiledFunction; blobs
- [x] Export / Import / Get, atomic writing, compression
- [x] DumpSave and restoring definitions; rules restored in saved order
- [x] adversarial suite, ASan/UBSan, leaks, golden files, documentation
- Review: defining n pattern rules on one symbol from source is still O(n^2)
  (4000 rules: 2.5 s, `add_rule_in`); only restoring avoids it.

## Found by the documentation audit (2027-01-02), not fixed

Each was reproduced by the writer of the page; the pages describe the present behaviour.

- [ ] `LinearSolve[{{Sin[x]^2, 1 - Cos[x]^2}, {1, 1}}, {1, 2}]` divides by a hidden zero (singular matrix).
- [ ] `LinearSolve[..., ZeroTest -> f]` is routed to the `Method` parser and never works.
- [ ] `LinearSolve[{{2, 3}, {3, 2}}, {1, 0}, Modulus -> 6]` stays unevaluated; the answer is `{2, 3}`.
- [ ] `FindPeaks` / `PeakDetect` read `Padding` and `InterpolationOrder` and ignore them (`fp_common`).
- [ ] `VectorAngle[{1, 0}, {I, 0}]` is `1/2 Pi + I ArcSinh[1]`, with machine input `1.5708`; no `NDArray` support.
- [ ] `BlockMap[f, m, {2, 2}]` maps at level 1 only.
- [ ] `$IterationLimit = n` is accepted and has no effect.
- [ ] After ``Begin["Zz`"]``, the names `w` and `k` resolve to ``Global` ``.
- [ ] `Import["f.csv"]` stays unevaluated with no message; `ImportString[s, "CSV"]` is `$Failed`.
- [ ] `SequenceCases[..., Overlaps -> All]` is taken as `False`; `Options[SequenceCases]` is `{}`.
- [ ] `NIntegrate[DiracDelta[x - 1/3], {x, 0, 1}]` is `0.` with no warning.
- [ ] `LambertW[x]` does not compile, `ProductLog[x]` does.
- [ ] `Reduce[x^2 - 2 y^2 == 1, {x, y}, Integers]` stays unevaluated.
- [ ] `Product[1 + x/k, {k, 1, Infinity}, VerifyConvergence -> False]` gives `Infinity/(E^x Gamma[1 + x])`; the `E^x` is wrong.
- [ ] `PolynomialQuotientRemainder[{x^2, x^3}, x - 1, x]` takes the list as a polynomial.
- [ ] `NDSolve` evaluates `StepMonitor` / `EvaluationMonitor` once with the variables unset (`nd_valid_option`);
  `NormFunction` is stored and never used.
- [ ] `ParametricFunction`: `pf'[2]` of a pure-function result is garbage; with `WhenEvent` it is `$Failed`;
  `NMinimize` over one prints `D::ivar`.
- [ ] `NSum` ignores `EvaluationMonitor` and accepts an unknown `Method` silently.
- [ ] `Sum` / `Product` accept `Regularization` and `GeneratedParameters` and ignore them; `Sum[Sin[k x], {k, 1, n}]` has no closed form.
- [ ] `NDEigenvalues` rejects an interval given as `Element[{x}, Line[...]]`.
- [ ] `make check-tutorials`: 20 pages under `site/docs/tutorials/integration-methods/` show outputs of older versions
  (96 examples; the same on v0.7760, so not new). Mostly other forms of the same antiderivative; the text around them
  needs reading too.

Graphics (reported by the writer of the pages; "source" = read in the code, not run):

- [ ] Setting an option to its default changes the plot: `RegionFunction -> None` removes the curve (Plot,
  ParametricPlot, PolarPlot, the 3-D parametric heads, RegionPlot, ContourPlot); `ColorFunction -> Automatic`
  greys it; `MeshStyle` / `ContourStyle -> Automatic` put the symbol into the graphic.
- [ ] Site / notebook figures (`graphics_json.c`): exact fractions are misread (`1/2` as the point 1, 2); `Arrow`,
  `Text`, `Rectangle[{x, y}]`, ellipses and arcs are not drawn; multi-part `Line` / `Polygon` come out empty (PDF
  too); `Opacity` in `Directive`, RGBColor's 4th argument and `PointSize` are ignored.
- [ ] PDF: ellipses and arcs become full circles; a numeric `AspectRatio` and `FrameLabel` are ignored;
  `Graphics[Circle[{0, 0}, 2]]` is cut off.
- [ ] `Plot[Tooltip[Sin[x], "s"], ...]` draws nothing; `ListPlot[{Tooltip[1, "a"], 2, 3}]` loses a point.
- [ ] Plot: `Mesh -> {{0.5, 1}}` keeps one position; `PointSize` in `MeshStyle` is overridden; `MaxPlotPoints` does
  not cap the first samples.
- [ ] `PlotLegends`: given labels are replaced by numbers in ContourPlot and DiscretePlot; ContourPlot3D gives one
  entry for several levels.
- [ ] Ignored: `PlotMarkers`, `Joined -> {True, False}`, exact `AnimationRate` (source), `"ProgressSlider"`; in 3-D
  `AxesLabel`, `Boxed`, `ViewPoint`, `AspectRatio` (source).
- [ ] ParametricPlot regions scale only the first parameter for `ColorFunction` (source).
- [ ] `ToExpression[ToBoxes[Tooltip[x^2, "square"]]]` gains a `TooltipStyle` option.
- [ ] Help text against `Options`: ParametricPlot `AspectRatio`, ParametricPlot3D `Mesh`, Plot3D `ExclusionStyle`.

# Container audit: List, Association, LinkedList, NDArray, SparseArray (2027-01-02)

Decisions (user): a LinkedList behaves as a List, never by conversion; matrix functions
stay out of scope and unevaluated;
solvers do not accept a LinkedList of variables or equations (stay unevaluated);
Association and SparseArray follow the reference behaviour head by head, so there
is no central "act on the values" rule in the evaluator.

- [x] Sweep every head over every container (`tools/container_surface.py`)
- [x] Compare the flagged Association and SparseArray calls with the reference
- [x] Malformed results: Riffle, Tuples, three-argument ReplacePart on an Association
- [x] Packed List: UnitBox, UnitTriangle, HeavisidePi, HeavisideLambda with several arguments
- [x] NDArray: distances, FreeQ, Replace, structural heads, nested `{x, x}` threading
- [x] LinkedList: the remaining heads except matrix functions; review the other exemptions
- [x] Association: heads that act in the reference; heads that should stay unevaluated
- [x] SparseArray: heads that act in the reference
- [x] Timing pass
- [x] Tests, docs, changelog, version
