# The Mathilda Book — Roadmap

Each section below is scoped as **its own campaign**: plan it, write it, verify it,
then move on. Chapters are independent enough that they can be written in almost any
order once the foundation (Campaign 0) is in place. When you start a section, open a
plan for it, write to its `chapters/NN-slug.tex` + `examples/NN-slug/`, and update the
status here when done.

Read `CONTEXT.md` before writing any chapter.

## Status legend

- **Planned** — stub chapter exists; not yet written.
- **Drafting** — prose in progress.
- **Verified** — written, all transcripts generated, `make check-links` + `make pdf` clean.
- **Done** — Verified and reviewed.

## Foundation

| # | Section | File | Status |
|---|---------|------|--------|
| 0 | Toolchain, `CONTEXT.md`, `ROADMAP.md`, front matter | `mathilda.sty`, `tools/`, `Makefile`, `frontmatter/` | **Done** |

## Getting Started (Chapters 1–3)

| # | Section | File | Status |
|---|---------|------|--------|
| 1 | About Mathilda | `chapters/01-about.tex` | **Verified** (pilot) |
| 2 | Compiling and Running Mathilda | `chapters/02-building.tex` | **Verified** (first pass) |
| 3 | A Brief Introduction to Mathilda | `chapters/03-introduction.tex` | **Verified** (first pass) |

**Ch. 2 scope.** The practical on-ramp: obtaining the source, the toolchain (the
GCC-not-clang rule), required vs. optional libraries and the `USE_*` graceful-
degradation flags, per-OS dependency installation, building, the first interactive
session, how the REPL works (In/Out history, `%`, `;` suppression, Readline editing,
`?name`/`Names`/`Information` help, quitting), the three run modes (`-file` scripts,
the interactive REPL, the NDJSON pipe), and building/running the test suite. Every
Mathilda transcript verified; shell commands shown as hand-authored `shell` listings.

**Ch. 3 scope.** A whirlwind tour across the whole system, breadth over depth, meant
to grow over time. First pass (written) covers: numbers exact/approximate, number
theory, algebra (expand, collect, factor over Q and over algebraic extensions),
calculus (derivatives, partials, limits, integrals), numerical calculus (ND,
NIntegrate, NSum, FindRoot), and programming (pattern matching, procedural,
functional). Every example verified. Natural future additions: linear algebra, special
functions, and a first plot. **Deferred:** plotting the §3.5 NDSolve solution as a
figure — waiting on native Mathilda graphics export (coming soon), rather than
rendering sampled data through an external toolchain.

## Chapter 4 — Mathematics in Mathilda (sections 4.1–4.10)

This is one chapter (`chapters/04-mathematics.tex`) whose sections are the individual
mathematical domains, each its own file under `chapters/math/` and its own campaign.

| # | Section | File | Status |
|---|---------|------|--------|
| 4.1 | Arithmetic | `chapters/math/arithmetic.tex` | **Verified** |
| 4.2 | Algebra | `chapters/math/algebra.tex` | **Verified** |
| 4.3 | Calculus | `chapters/math/calculus.tex` | **Verified** |
| 4.4 | Linear Algebra | `chapters/math/linear-algebra.tex` | **Verified** |
| 4.5 | Numerical Calculus | `chapters/math/numerical-calculus.tex` | **Verified** |
| 4.6 | Number Theory | `chapters/math/number-theory.tex` | **Verified** |
| 4.7 | Special Functions | `chapters/math/special-functions.tex` | **Verified** |
| 4.8 | Statistics | `chapters/math/statistics.tex` | **Verified** |
| 4.9 | Computational Geometry | `chapters/math/geometry.tex` | **Verified** |
| 4.10 | Graphs | `chapters/math/graphs.tex` | **Verified** |

**Chapters after Ch. 4 (added in the v0.507 → v0.6664 pass, 2026-11-22).** Two new
chapters sit beside the Ch. 4 sections, and the Ch. 4 sections were brought current
(see `BOOK_UPDATE_REVIEW.md` for the row-by-row record):

| # | Chapter | File | Status |
|---|---------|------|--------|
| — | Symbolic Integration | `chapters/integration.tex` | **Drafting** (first pass written) |
| — | Certified Answers (Lean 4) | `chapters/certified-answers.tex` | **Drafting** (first pass written) |

**Symbolic Integration scope.** Liouville's theorem and the shape of an answer;
rational functions (Hermite, Lazard–Rioboo–Trager); the transcendental tower (log,
exp, hypertangent and Liouvillian levels, the structure theorem, the certified and
parametric RDE); algebraic functions by Trager's algorithm (integral basis,
residues by Galois orbit, divisor torsion, parameters); mixed towers by Bronstein's
algorithm (special places, Phase 5 over a curve, Galois components); the
ParallelMixedTower method; the cascade, its messages (`nonelem` only with a proof,
`incomplete`), the FriCAS comparison, and an open-gaps box. The calculus section keeps
a short pointer subsection under the old label `ssec:calc-integrate`.

**Certified Answers scope.** Why a CAS answer should come with a certificate; the
certificates Mathilda already makes (PossibleZeroQ, Reduce/SOS, Risch, Minimize);
`LeanForm`, `Certify` (kinds, engines, consensus), `Refute`, `Conjecture`,
`LeanVerify`, the trust boundary, the `lean/` tactics, and the limits. The build
machine has no Lean, so the transcripts show what Mathilda does without one
(`"Verify" -> False`, `Engine -> "Exact"`); Lean source appears only in labelled
illustrative listings.

**§4.1 Arithmetic scope** (broadened beyond the original three-subsection outline):
- **Types & operators** — the numeric heads (`Head`), and how `+ - * / ^` reduce to
  the `Plus`/`Times`/`Power` primitives (`FullForm`).
- **Machine-precision** — internal sizes/limits of machine ints and doubles; that
  Mathilda does **not** use significance arithmetic; the wide-exponent machine real.
- **Arbitrary precision** — how machine, GMP bignum, and MPFR computations mix and
  hand off; automatic promotion/demotion; `N[expr, prec]`; precision literals; contagion.
- **Complex numbers** — `Complex[re,im]`, exact Gaussian integers vs inexact complex,
  `Re`/`Im`/`ReIm`/`Conjugate`/`Abs`/`Arg`/`ComplexExpand`.
- **Rounding & integer division** — `Floor`/`Ceiling`/`Round` (banker's), `IntegerPart`/
  `FractionalPart`, floored `Mod`/`Quotient`/`QuotientRemainder`, `GCD`/`LCM`.
- **Rational parts & cleanup** — `Numerator`/`Denominator`/`Rationalize`/`Chop`.
- **Interval arithmetic** — overview, classical examples, advanced uses (dependency
  problem), and a comparison with the ISO standard (IEEE 1788-2015: decorations, flavors).

**§4.2 Algebra scope.** Expand/Factor/Together/Cancel/Apart; polynomials over ℚ and
over algebraic number fields; GCD/resultants; Gröbner bases; Solve for polynomial
systems. Show the algorithms (square-free decomposition, Hensel lifting) in
`underhood` boxes. *(2026-09-26: added the closing subsections "Simplifying under
assumptions" documenting `Refine` — assumption-driven rewrites and relational decisions
via the Reduce/CAD entailment — and "Is it zero?" documenting `PossibleZeroQ` (features,
the reliable-False/heuristic-True asymmetry, efficiency vs Simplify, Richardson's theorem
moved here from the linear-algebra ZeroTest discussion).)*

**§4.3 Calculus scope** (Verified): 4.3.1 Derivatives (`D`/`Dt`/`Derivative` +
`Grad`/`Div`/`Curl`/`Laplacian`), 4.3.2 Limits, 4.3.3 Series, 4.3.4 Residues,
4.3.5 Indefinite integration (since 2026-11-22 a pointer to the Symbolic Integration
chapter), 4.3.6 Definite
integration (contour methods, Mellin, symmetry), and **4.3.7 Differential equations
(`DSolve`)** — first-order families, linear const-/variable-coefficient (Kovacic,
Frobenius), special-function ODEs, systems, Lie point symmetry, integrating factors,
PDEs, and BVP/Sturm–Liouville. Written 2026-09-25.

**§4.4 Linear Algebra scope** (Verified). Vectors/matrices as expressions;
Dot/Det/Inverse; solving & reduction (`LinearSolve`/`LeastSquares`/`RowReduce`/
`NullSpace`, and the `ZeroTest` option for exact reduction); the decompositions
(LU/QR/SVD/**Schur**/**Jordan**); eigen-problems; the machine-precision (LAPACK) vs
exact/MPFR split; packed arrays for speed; functions of a matrix; sparse matrices
(`sec:linalg-sparse`: direct, Krylov and eigen solvers on `SparseArray`).

**§4.5 Numerical Calculus scope.** `ND`, `NIntegrate`, `NSum`/`NProduct`, `NDSolve`,
`NLimit`/`NSeries`, `FindRoot`; accuracy/precision goals; when and why to go numeric.

**§4.6 Number Theory scope.** Primes, factorization pipeline (Rho, P±1, ECM),
modular arithmetic, Diophantine equations (`Solve[..., Integers]`), continued
fractions.

**§4.7 Special Functions scope.** Gamma/Zeta/PolyGamma families, Bessel/Airy,
error functions, hypergeometric functions; exact values, symbolic identities, and
rigorous `acb` numerics via FLINT.

**§4.8 Statistics scope** (Verified). Descriptive statistics on classical applied
datasets: location (`Mean`/`Median`/`Commonest`, median robustness on Newcomb's
1882 light-timing data); spread (`Variance`/`StandardDeviation`/`RootMeanSquare`,
Bessel's correction, on Michelson's 1879 speed-of-light data); the five-number
summary (`Min`/`Quartiles`/`Max` on Cavendish's 1798 density data); shape
(`Moment`/`CentralMoment`/`Skewness`/`Kurtosis`); covariance and correlation
(Anscombe's quartet as the cautionary headline); moving statistics
(`MovingAverage`/`MovingMedian`/`ExponentialMovingAverage`); frequencies
(`Tally`/`Counts`); and the bridge to probability (`RandomVariate`/`PDF`/
`LearnDistribution`, the law of large numbers). Ch. 3 gets a short tour section
(§3.11). Exact-while-exact throughout, with packed-array/`Compile` notes.

**§4.9 Computational Geometry scope** (Verified). `Area`/`Perimeter` (shoelace),
`RegionCentroid`, `RegionMember` (point-in-polygon), `ConvexHullRegion` (monotone
chain) over `Polygon`/point sets, with exact GMP-rational coordinates. Written
2026-09-25.

**§4.10 Graphs scope** (Verified). `Graph` construction, `VertexList`/`EdgeList`,
`AdjacencyMatrix`/`WeightedAdjacencyMatrix`/`EdgeWeight`, generators (`StarGraph`,
`RandomGraph`), `GraphDistance`/`FindShortestPath` (weighted Dijkstra),
`FindVertexColoring` (exact minimal colouring), and `GraphPlot` (prose only — it
returns graphics, no text transcript). Written 2026-09-25.

**New chapters (2026-09-28, Verified):** The Mathilda Notebook (`chapters/notebook.tex`,
after Chapter 3), Graphs and Hypergraphs (`chapters/graphs-hypergraphs.tex`, which follows §4.10),
Numerical Optimization (`chapters/optimization.tex`), Machine Learning
(`chapters/machine-learning.tex`) and Image Processing (`chapters/image-processing.tex`). The last
four follow Chapter 4. Examples are in `examples/<chapter>/` and figures in `figures/<chapter>/`.

**Signal Processing (2026-12-25, Verified):** `chapters/signal-processing.tex`, after Image
Processing. Sampling and aliasing, the DFT, windows and leakage, spectral estimation (Welch,
multitaper, Lomb–Scargle), the short-time transform, LTI models, IIR design and the bilinear
transform, second-order sections, filtering, FIR design, multirate, peaks, the analytic signal,
cepstra, smoothing and splines, linear prediction, and speed and compilation against SciPy.
27 sessions in `examples/signal-processing/`, 5 figures in `figures/signal-processing/`.

## The System (Chapters 5–9)

| # | Chapter | File | Status |
|---|---------|------|--------|
| 5 | Graphics | `chapters/05-graphics.tex` | Planned |
| 6 | Data Structures | `chapters/06-data-structures.tex` | **Verified** |
| 7 | Programming in Mathilda | `chapters/07-programming.tex` | **Verified** |
| 8 | Compilation and the Compiler | `chapters/08-compilation.tex` | **Verified** |
| 9 | Data I/O | `chapters/09-data-io.tex` | **Verified** |

**Ch. 5 Graphics scope.** `Plot`/`Plot3D`/`ListPlot`/`Graphics`/`Show` primitives,
options, the adaptive sampler. **Toolchain note:** graphics return `plot`/`image`
messages over the pipe, not text — this campaign must extend `build_examples.py` to
capture and embed rendered figures (a new deliverable, not just prose).

**Ch. 6 Data Structures scope.** Expression trees (everything is an expression);
Lists; Associations; NDArrays and packed arrays — the substrate that makes numeric
work fast. Heavy `underhood`/`performance` content. *(2026-09-26: §6.3 Associations
refreshed for the v0.198–v0.201 overhaul — slicing to sub-associations, the new
"Associations are atoms" and "Operator forms, slots, and pipelines" subsections, and
key-set algebra + joins in Aggregating.)*

**Ch. 7 Programming scope** (per outline): pattern matching, procedural programming,
functional programming — the three paradigms Mathilda supports, and how they compose.

**Ch. 8 Compilation scope** (Verified). `Compile[]`, `CompileDiagnostics`,
`CompilePrint`, and the `CompiledFunction` object; the bytecode VM (typed monomorphic
opcodes, register banks, threaded dispatch); the fallback contract; the compilable
subset as a **cliff**; auto-compilation and the `$AutoCompilation` switch; rank-1
arrays, packing and fusion; and machine integers / overflow / arbitrary precision
(`WorkingPrecision`, `"BigIntegers"`). (This is the `Compile[]` *builtin*, distinct
from Chapter 2's build-the-software material.) The bytecode listings are captured
from the real binary by a new `\compileprint` macro + `book/tools/gen_compileprint.py`
(CompilePrint's disassembly is a raw stdout write, not carried on the In/Out pipe).
Written 2026-09-25.

**Ch. 9 Data I/O scope** (Verified). The stream layer now exists (`src/io/`), so this
was written 2026-09-25 covering what is implemented: `OpenWrite`/`OpenRead`/
`OpenAppend`, `Write`/`WriteString`/`Read`/`Close`, `Streams`/`StreamPosition`,
`ReadList` (type-directed), and `Get`/`Put`. It is scrupulously explicit about the
gaps: `Import`/`Export` are raster-image only (they stay unevaluated on data files),
there is no CSV/JSON parser, and `ReadString`/`BinaryRead`/`CopyFile`/`DeleteFile`
etc. are not implemented.

## The Project (Chapters 10–13)

| # | Chapter | File | Status |
|---|---------|------|--------|
| 10 | The Internals of Mathilda | `chapters/10-internals.tex` | **Verified** |
| 11 | The Development of Mathilda | `chapters/11-development.tex` | Planned |
| 12 | Contributing to Mathilda | `chapters/12-contributing.tex` | Planned |
| 13 | About the Author | `chapters/13-about-the-author.tex` | Planned |

**Ch. 10 Internals scope** (Verified). The C-level, nitty-gritty depth behind
Appendix A — ten sections, the largest chapter in the book: 10.1 expression trees
(the `Expr` tagged union, refcount/stamp/hash metadata, int64↔bignum promotion);
10.2 the evaluator (`evaluate`/`evaluate_step`, the full ordered per-call step
sequence, O(1) attribute reads, the eval-clock/GROUND fixed-point cache,
`$RecursionLimit` vs the hardcoded `$IterationLimit`, an attribute-bit table);
10.3 non-standard evaluation (Hold attributes, Evaluate/Unevaluated/ReleaseHold,
Set vs SetDelayed, Module alpha-renaming vs Block dynamic vs With lexical scoping);
10.4 the pattern matcher (`MatchEnv`, backtracking by count-rollback, non-linear
patterns, the sequence partition/subset search, guards re-entering `evaluate`);
10.5 rules and the symbol table (specificity ordering — *not* recency — the dispatch
pre-filter, interning, `SYM_*` pointers, contexts, the Replace family); 10.6 memory
management (`expr_copy` as a refcount bump, copy-on-write, the builtin ownership
contract, the node/args pools); 10.7 the parser and the printer; 10.8 the
read–eval–print loop and session state (`$Line`, `$PreRead`/`$Pre`/`$Post`/
`$PrePrint`, In/Out, `%`/`%%`, shown inert under the batch pipe as proof the loop is
a layer); 10.9 numbers and the packed-array substrate (the transparency gate,
cross-ref Ch 6/8); 10.10 bootstrapping (startup order, the two-tier C+`.m` design).
Five hand-quoted C excerpts via a new `ccode` listing style; three framed diagrams.
Written 2026-09-25.

**Ch. 11 Development scope.** How Mathilda is built, including the AI-in-the-loop
workflow; the testing, benchmarking, and audit machinery (the packed-array/compile
gates).

**Ch. 12 Contributing scope.** Adapted from `docs/extending.md`: adding a builtin, a
module, a pattern, an operator; the coding standards and the C99 portability gate.

**Ch. 13 About the Author.** Short.

## Appendices

| # | Section | File | Status |
|---|---------|------|--------|
| A | System Architecture at a Glance | `chapters/appendix-architecture.tex` | **Verified** |

**Appendix A** is a high-level map of the system: the evaluation pipeline
(parser → evaluator → printer), the "everything is an expression" data model
(with verified `FullForm`/`Head` transcripts), how a call is evaluated
(attributes, the step sequence, fixed-point rule composition), the pattern
matcher and rule engine, a condensed source-tree diagram, and the startup /
module-initialization flow. It distills `SPEC.md` for a reader and forward-refers
to Ch. 10 (Internals) for depth. Further appendices can follow the same pattern.

## Back matter

Colophon (**Done** — stub in `frontmatter/colophon.tex`), Bibliography (grows with
`references.bib`), Index (populate `\index{}` entries as chapters are written).
