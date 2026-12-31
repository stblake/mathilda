# Mathilda Specification

Mathilda is a tiny, AI Agent-generated, symbolic computer algebra system (CAS) written in the C programming language. Throughout this spec, "the reference" is the established CAS whose architecture and behaviour Mathilda reproduces; every value, message and timing quoted against it was verified by running it, never recalled. It supports a recursive expression model, pattern matching, rewriting rules, and a small library of built-in functions.

The name, Mathilda is inspired by David Stoutemyer's PICOMATH-80 tiny computer algebra system.

This file is the entry point. Detailed material lives under [`docs/spec/`](docs/spec/).

## Foundations

| Topic | File |
|-------|------|
| Expression structure (atoms, function nodes, types) | [`docs/spec/expression-structure.md`](docs/spec/expression-structure.md) |
| Operators and precedence | [`docs/spec/operators.md`](docs/spec/operators.md) |
| Known limitations | [`docs/spec/limitations.md`](docs/spec/limitations.md) |
| Technical implementation details | [`docs/spec/architecture.md`](docs/spec/architecture.md) |
| Performance notes (poly, deriv, limit) | [`docs/spec/performance.md`](docs/spec/performance.md) |
| Interactive REPL (line editor, interrupt, history, completion, themes, status line, slash commands, mods) | [`docs/spec/repl.md`](docs/spec/repl.md) |

For a deeper architectural treatment (subsystem boundaries, evaluation pipeline, memory ownership rules, extension recipes), see the top-level [`SPEC.md`](SPEC.md).

## Built-in function reference

Each category lives in [`docs/spec/builtins/`](docs/spec/builtins/):

| Category | File |
|----------|------|
| Structural manipulation (`Part`, `Head`, `First`, `Insert`, `Span`, ...) | [`builtins/structural-manipulation.md`](docs/spec/builtins/structural-manipulation.md) |
| Expression information (`AtomQ`, `Length`, `Depth`, `LeafCount`, ...) | [`builtins/expression-information.md`](docs/spec/builtins/expression-information.md) |
| Time and date (`Timing`, `RepeatedTiming`, ...) | [`builtins/time-and-date.md`](docs/spec/builtins/time-and-date.md) |
| Linear algebra (`Dot`, `Det`, `Inverse`, `Cross`, `Norm`, `Eigenvalues`, `Eigenvectors`, ...) | [`builtins/linear-algebra.md`](docs/spec/builtins/linear-algebra.md) |
| Statistics (`Mean`, `Variance`, `Median`, ...) | [`builtins/statistics.md`](docs/spec/builtins/statistics.md) |
| Machine learning (`Standardize`, `PrincipalComponents`, clustering kernels) | [`builtins/machine-learning.md`](docs/spec/builtins/machine-learning.md) |
| Random number generation | [`builtins/random-number-generation.md`](docs/spec/builtins/random-number-generation.md) |
| String operations | [`builtins/string-operations.md`](docs/spec/builtins/string-operations.md) |
| Arithmetic (`Plus`, `Times`, `Power`, `Mod`, `Factorial`, `Binomial`, ...) | [`builtins/arithmetic.md`](docs/spec/builtins/arithmetic.md) |
| Number theory (`GCD`, `LCM`, `PowerMod`, `PrimeQ`, `FactorInteger`, `EulerPhi`, ...) | [`builtins/number-theory.md`](docs/spec/builtins/number-theory.md) |
| Bitwise operations (`BitLength`, ...) | [`builtins/bitwise.md`](docs/spec/builtins/bitwise.md) |
| Algebra (`Factor`, `Expand`, `Together`, `Apart`, `GroebnerBasis`, ...) | [`builtins/algebra.md`](docs/spec/builtins/algebra.md) |
| Algebraic curves (`AlgebraicCurve`, `AlgebraicCurveGenus`, `PuiseuxSeries`, `IntegralBasis`, `PeriodMatrix`, ...) | [`builtins/algebraic-curves.md`](docs/spec/builtins/algebraic-curves.md) |
| Solutions of equations (`Solve`, `SolveAlways`, `Root`, `ToRadicals`, `Eliminate`, ...) | [`builtins/solutions-of-equations.md`](docs/spec/builtins/solutions-of-equations.md) |
| Comparisons (`Equal`, `Less`, `Greater`, `SameQ`, `Inequality`, ...) | [`builtins/comparisons.md`](docs/spec/builtins/comparisons.md) |
| Calculus (`D`, `Integrate`, `Limit`, ...) | [`builtins/calculus.md`](docs/spec/builtins/calculus.md) |
| Simplification (`Simplify`, `SimplifyCount`, `Assuming`, `$Assumptions`, `Element`, ...) | [`builtins/simplification.md`](docs/spec/builtins/simplification.md) |
| Power series (`Series`, `SeriesData`, `Normal`, ...) | [`builtins/power-series.md`](docs/spec/builtins/power-series.md) |
| Elementary functions (trig, hyperbolic, log, exp) | [`builtins/elementary-functions.md`](docs/spec/builtins/elementary-functions.md) |
| Mathematical constants (`Pi`, `E`, `Degree`, `EulerGamma`, `Catalan`, `GoldenRatio`, `Glaisher`, `Khinchin`, ...) | [`builtins/mathematical-constants.md`](docs/spec/builtins/mathematical-constants.md) |
| Special functions (`Gamma`, `Pochhammer`, `HypergeometricPFQ`, `Hypergeometric0F1`/`1F1`/`2F1`, ...) | [`builtins/special-functions.md`](docs/spec/builtins/special-functions.md) |
| Numerical calculus (`ND`, `NIntegrate`, `NSum`, `NProduct`, `NLimit`, `NSeries`, `NResidue`, `FindMinimum`, `FindMaximum`, `NMinimize`, `NMaximize`, ...) | [`builtins/numerical-calculus.md`](docs/spec/builtins/numerical-calculus.md) |
| Fourier transforms (`Fourier`, `InverseFourier`) | [`builtins/fourier-transforms.md`](docs/spec/builtins/fourier-transforms.md) |
| Signal processing (`RecurrenceFilter`, `HammingWindow`, `PeriodogramArray`, `ButterworthFilterModel`, `TransferFunctionModel`, `FindPeaks`, ...) — scipy.signal / MATLAB SPT core, machine precision | [`builtins/signal-processing.md`](docs/spec/builtins/signal-processing.md) |
| Computational geometry (`Area`, `Perimeter`, `RegionCentroid`, `RegionMember`, `ConvexHullRegion`) | [`builtins/geometry.md`](docs/spec/builtins/geometry.md) |
| Lists and iteration (`Table`, `Range`, `Map`, `Do`, ...) | [`builtins/lists-and-iteration.md`](docs/spec/builtins/lists-and-iteration.md) |
| Data structures (`Association`/`<\|...\|>`, `Keys`, `Values`, `Lookup`, `Counts`, `GroupBy`, `Merge`, ...) | [`builtins/data-structures.md`](docs/spec/builtins/data-structures.md) |
| Functional programming (`Function`, `Apply`, `Select`, ...) | [`builtins/functional-programming.md`](docs/spec/builtins/functional-programming.md) |
| Control flow (`If`, `Which`, `Switch`, `For`, `While`) | [`builtins/control-flow.md`](docs/spec/builtins/control-flow.md) |
| Assignment and rules (`Set`, `SetDelayed`, `Rule`, `RuleDelayed`) | [`builtins/assignment-and-rules.md`](docs/spec/builtins/assignment-and-rules.md) |
| Scoping constructs (`Module`, `Block`, `With`) | [`builtins/scoping-constructs.md`](docs/spec/builtins/scoping-constructs.md) |
| Pattern matching (`MatchQ`, `Cases`, `DeleteCases`, `Position`, `Count`, ...) | [`builtins/pattern-matching.md`](docs/spec/builtins/pattern-matching.md) |
| File I/O (`Get`, `ReadList`, `Read`, `OpenRead`, `OpenWrite`, `OpenAppend`, `Write`, `WriteString`, `Close`, `Streams`, `StreamPosition`, `SetStreamPosition`, `Put`, `PutAppend`, `>>`, `>>>`, `Import`, `ImportString`, `$AllowInternet`, `InitializationValue`, `Export`, `Run`, `RunProcess`) | [`builtins/file-io.md`](docs/spec/builtins/file-io.md) |
| Graphics (`Graphics`, `Graphics3D`, `Show`, `Plot`, `Plot3D`, `StreamPlot`, `Arrow`, `Point`, `Line`, `Rectangle`, `Circle`, `Disk`, `Polygon`, `Text`, ...) | [`builtins/graphics.md`](docs/spec/builtins/graphics.md) |
| Graphs (`Graph`, `DirectedEdge`, `UndirectedEdge`, `GraphQ`, `VertexList`, `EdgeList`, `AdjacencyMatrix`, `FindShortestPath`, `TopologicalSort`, `GraphPlot`, ...) | [`builtins/graphs.md`](docs/spec/builtins/graphs.md) |
| Hypergraphs (`Hypergraph`, `HypergraphQ`, `HypergraphDual`, `HypergraphLineGraph`, `HyperedgeConnectedComponents`, `RandomHypergraph`, `TransversalHypergraph`, ...) | [`builtins/hypergraphs.md`](docs/spec/builtins/hypergraphs.md) |
| Packed arrays (`ToNDArray`/`ToPackedArray`, `FromNDArray`/`FromPackedArray`, `NDArrayQ`, `$AutoArrayPacking`) — invisible dense storage for ordinary `List`s | [`builtins/packed-arrays.md`](docs/spec/builtins/packed-arrays.md) |
| FLINT context (`` FLINT`PolynomialGCD ``, `` FLINT`Factor ``, `` FLINT`Det ``, `` FLINT`Zeta ``, ...) — direct access to the FLINT-backed kernels | [`builtins/flint.md`](docs/spec/builtins/flint.md) |
| BLAS context (`` BLAS`ddot ``, `` BLAS`dgemv ``, `` BLAS`dgemm ``, `` BLAS`zgemm ``, ...) — direct access to the machine-precision BLAS kernels | [`builtins/blas.md`](docs/spec/builtins/blas.md) |
| LAPACK context (`` LAPACK`dgesv ``, `` LAPACK`dgeqrf ``, `` LAPACK`dgesdd ``, `` LAPACK`dgeev ``, ...) — direct access to the LAPACK drivers | [`builtins/lapack.md`](docs/spec/builtins/lapack.md) |
| Image processing (`Image`, `ImageQ`, `ImageDimensions`, `ImageChannels`, `ImageType`, `ImageData`) — the raster representation and its accessors | [`builtins/image-processing.md`](docs/spec/builtins/image-processing.md) |
| Experimental context (`` Experimental`FeynCalc`DiracTr ``) — native C kernels matching a reference Wolfram-language definition exactly | [`builtins/experimental.md`](docs/spec/builtins/experimental.md) |
| Formal verification (`LeanForm`, `Certify`, `ProofObject`, `Refute`, `Conjecture`, `LeanVerify`, `$LeanExecutable`, `$LeanProject`, `$LeanVersion`, `` Lean`Internal`Oracle ``) — Lean 4 certificates for Mathilda's results, judged by the Lean kernel, and the Lean-side tactics in `lean/` | [`builtins/formal-verification.md`](docs/spec/builtins/formal-verification.md) |
| Notation declarations (`Notation`, `RemoveNotation`, `InfixNotation`, `RemoveInfixNotation`) — honoured by typed input (REPL, `-file`, pipe, `ToExpression`, `MakeExpression`) only | [`builtins/notation.md`](docs/spec/builtins/notation.md) |

## Changelog

Detailed feature-addition and bug-fix notes, organized by week (Mon – Sun, keyed by Monday's date), in [`docs/spec/changelog/`](docs/spec/changelog/):

| Week (Mon – Sun) | File |
|------------------|------|
| 2026-04-20 → 2026-04-26 | [`changelog/2026-04-20.md`](docs/spec/changelog/2026-04-20.md) |
| 2026-04-27 → 2026-05-03 | [`changelog/2026-04-27.md`](docs/spec/changelog/2026-04-27.md) |
| 2026-05-04 → 2026-05-10 | [`changelog/2026-05-04.md`](docs/spec/changelog/2026-05-04.md) |
| 2026-05-11 → 2026-05-17 | [`changelog/2026-05-11.md`](docs/spec/changelog/2026-05-11.md) |
| 2026-05-18 → 2026-05-24 | [`changelog/2026-05-18.md`](docs/spec/changelog/2026-05-18.md) |
| 2026-05-25 → 2026-05-31 | [`changelog/2026-05-25.md`](docs/spec/changelog/2026-05-25.md) |
| 2026-06-01 → 2026-06-07 | [`changelog/2026-06-01.md`](docs/spec/changelog/2026-06-01.md) |
| 2026-06-08 → 2026-06-14 | [`changelog/2026-06-08.md`](docs/spec/changelog/2026-06-08.md) |
| 2026-06-15 → 2026-06-21 | [`changelog/2026-06-15.md`](docs/spec/changelog/2026-06-15.md) |
| 2026-06-22 → 2026-06-28 | [`changelog/2026-06-22.md`](docs/spec/changelog/2026-06-22.md) |
| 2026-06-29 → 2026-07-05 | [`changelog/2026-06-29.md`](docs/spec/changelog/2026-06-29.md) |
| 2026-07-06 → 2026-07-12 | [`changelog/2026-07-06.md`](docs/spec/changelog/2026-07-06.md) |
| 2026-07-13 → 2026-07-19 | [`changelog/2026-07-13.md`](docs/spec/changelog/2026-07-13.md) |
| 2026-07-20 → 2026-07-26 | [`changelog/2026-07-20.md`](docs/spec/changelog/2026-07-20.md) |
| 2026-07-27 → 2026-08-02 | [`changelog/2026-07-27.md`](docs/spec/changelog/2026-07-27.md) |
| 2026-08-03 → 2026-08-09 | [`changelog/2026-08-03.md`](docs/spec/changelog/2026-08-03.md) |
| 2026-08-10 → 2026-08-16 | [`changelog/2026-08-10.md`](docs/spec/changelog/2026-08-10.md) |
| 2026-08-17 → 2026-08-23 | [`changelog/2026-08-17.md`](docs/spec/changelog/2026-08-17.md) |
| 2026-08-24 → 2026-08-30 | [`changelog/2026-08-24.md`](docs/spec/changelog/2026-08-24.md) |
| 2026-08-31 → 2026-09-06 | [`changelog/2026-08-31.md`](docs/spec/changelog/2026-08-31.md) |
| 2026-09-07 → 2026-09-13 | [`changelog/2026-09-07.md`](docs/spec/changelog/2026-09-07.md) |
| 2026-09-14 → 2026-09-20 | [`changelog/2026-09-14.md`](docs/spec/changelog/2026-09-14.md) |
| 2026-09-21 → 2026-09-27 | [`changelog/2026-09-21.md`](docs/spec/changelog/2026-09-21.md) |
| 2026-09-28 → 2026-10-04 | [`changelog/2026-09-28.md`](docs/spec/changelog/2026-09-28.md) |
| 2026-10-05 → 2026-10-11 | [`changelog/2026-10-05.md`](docs/spec/changelog/2026-10-05.md) |
| 2026-10-12 → 2026-10-18 | [`changelog/2026-10-12.md`](docs/spec/changelog/2026-10-12.md) |
| 2026-10-19 → 2026-10-25 | [`changelog/2026-10-19.md`](docs/spec/changelog/2026-10-19.md) |
| 2026-10-26 → 2026-11-01 | [`changelog/2026-10-26.md`](docs/spec/changelog/2026-10-26.md) |
| 2026-11-02 → 2026-11-08 | [`changelog/2026-11-02.md`](docs/spec/changelog/2026-11-02.md) |
| 2026-11-09 → 2026-11-15 | [`changelog/2026-11-09.md`](docs/spec/changelog/2026-11-09.md) |
| 2026-11-16 → 2026-11-22 | [`changelog/2026-11-16.md`](docs/spec/changelog/2026-11-16.md) |
| 2026-11-23 → 2026-11-29 | [`changelog/2026-11-23.md`](docs/spec/changelog/2026-11-23.md) |
| 2026-11-30 → 2026-12-06 | [`changelog/2026-11-30.md`](docs/spec/changelog/2026-11-30.md) |
| 2026-12-07 → 2026-12-13 | [`changelog/2026-12-07.md`](docs/spec/changelog/2026-12-07.md) |
| 2026-12-14 → 2026-12-20 | [`changelog/2026-12-14.md`](docs/spec/changelog/2026-12-14.md) |
| 2026-12-21 → 2026-12-27 | [`changelog/2026-12-21.md`](docs/spec/changelog/2026-12-21.md) |
| 2026-12-28 → 2027-01-03 | [`changelog/2026-12-28.md`](docs/spec/changelog/2026-12-28.md) |

New entries land in the file for the current week (use the Monday-date of that week as the filename, format `YYYY-MM-DD.md`). When a change touches a built-in's documented behavior, the corresponding `docs/spec/builtins/*.md` file is updated as well; the changelog records the rationale and timing.
