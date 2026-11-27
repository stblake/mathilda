# Docs-site gap review (2026-11-28)

The published reference (https://stblake.github.io/mathilda/) was last regenerated at
v0.460 (c85feef13). At v0.6767, `site/generate.py`'s `discover_builtins()` finds **1332**
public builtins; `site/docs/assets/builtins.json` has **1129**. **216 builtins have no page.**

Findings:
- No discovery regression. Heads such as `And`, `Or` and `ArcSinh` were simply undocumented
  at v0.460. Their docstrings arrived later (e.g. the inverse-hyperbolic and logic
  docstrings in `src/info.c` / `src/boolean.c`, v0.6752's audit wave).
- 177 of the 216 already have a spec section in `docs/spec/builtins/`. **39 have none**
  (marked `-` below), so a spec section is authored for each.
- None of the 216 has a `site/overlays/` or `site/impl/` card yet.
- **No exclusions.** `RatCanonCancel` and `RatCanonNormalize` are internal test entry points
  of the rat_canon engine, but their sibling `RatCanonPrototype` is already published, so
  all three are published, each honestly labelled as an engine entry point.
- Triage marks `stub` for symbols that exist for compatibility: front-end or parallel
  kernels absent in Mathilda, whose value is a fixed constant or a sequential fallback.
  Their pages say exactly that.
- The 13 `FLINT`` names that builtins.json lists but `discover_builtins()` does not are
  produced by the separate `discover_flint_builtins()` pass, not dropped.

Authoring batches B1–B9 (one subagent each) plus four advanced integration tutorials:
see the table below.

| Name | Spec category | Module | Triage | Batch |
|---|---|---|---|---|
| `$BaseDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `$BronsteinCascadeBudget` | - | `src/calculus/integrate.c` | user-facing | B9 |
| `$CloudEvaluation` | expression-information | `src/core.c` | stub | B6 |
| `$ContextAliases` | expression-information | `src/info.c` | user-facing | B6 |
| `$FrontEnd` | expression-information | `src/core.c` | stub | B6 |
| `$HomeDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `$IgnoreEOF` | - | `src/dialog.c` | stub | B4 |
| `$InputFileName` | file-io | `src/info.c` | user-facing | B5 |
| `$InstallationDirectory` | file-io | `src/loadmodule.c` | user-facing | B5 |
| `$KernelCount` | expression-information | `src/core.c` | stub | B6 |
| `$KernelID` | expression-information | `src/core.c` | stub | B6 |
| `$MaxExtraPrecision` | - | `src/info.c` | user-facing | B3 |
| `$MaxPrecision` | expression-information | `src/core.c` | user-facing | B6 |
| `$MessageList` | control-flow | `src/message.c` | user-facing | B4 |
| `$MinPrecision` | expression-information | `src/core.c` | user-facing | B6 |
| `$Notebooks` | expression-information | `src/core.c` | stub | B6 |
| `$Packages` | expression-information | `src/info.c` | user-facing | B6 |
| `$Path` | - | `src/info.c` | user-facing | B5 |
| `$PathnameSeparator` | file-io | `src/info.c` | user-facing | B5 |
| `$PreferencesDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `$ProcessorCount` | expression-information | `src/meminfo.c` | user-facing | B6 |
| `$System` | expression-information | `src/core.c` | user-facing | B6 |
| `$SystemID` | expression-information | `src/core.c` | user-facing | B6 |
| `$SystemMemory` | expression-information | `src/meminfo.c` | user-facing | B6 |
| `$SystemWordLength` | expression-information | `src/core.c` | user-facing | B6 |
| `$TemporaryDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `$TragerCascadeBudget` | - | `src/calculus/integrate.c` | user-facing | B9 |
| `$UserBaseDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `$UserDocumentsDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `Abort` | control-flow | `src/core.c` | user-facing | B4 |
| `AbortProtect` | control-flow | `src/core.c` | user-facing | B4 |
| `AbsoluteFileName` | file-io | `src/info.c` | user-facing | B5 |
| `Adjugate` | linear-algebra | `src/info.c` | user-facing | B7 |
| `And` | - | `src/boolean.c` | user-facing | B4 |
| `AngerJ` | special-functions | `src/special_functions/angerweber.c` | user-facing | B1 |
| `Annulus` | geometry | `src/geometry_curves.c` | user-facing | B9 |
| `AppellF1` | special-functions | `src/special_functions/appell.c` | user-facing | B1 |
| `AppellF2` | special-functions | `src/special_functions/appell.c` | user-facing | B1 |
| `AppellF3` | special-functions | `src/special_functions/appell.c` | user-facing | B1 |
| `AppellF4` | special-functions | `src/special_functions/appell.c` | user-facing | B1 |
| `AppendTo` | structural-manipulation | `src/info.c` | user-facing | B8 |
| `ArcCosh` | - | `src/info.c` | user-facing | B3 |
| `ArcCot` | - | `src/info.c` | user-facing | B3 |
| `ArcCoth` | - | `src/info.c` | user-facing | B3 |
| `ArcCsc` | - | `src/info.c` | user-facing | B3 |
| `ArcCsch` | - | `src/info.c` | user-facing | B3 |
| `ArcLength` | geometry | `src/geometry_curves.c` | user-facing | B9 |
| `ArcSec` | - | `src/info.c` | user-facing | B3 |
| `ArcSech` | - | `src/info.c` | user-facing | B3 |
| `ArcSinh` | - | `src/info.c` | user-facing | B3 |
| `ArcTanh` | - | `src/info.c` | user-facing | B3 |
| `ArrayDepth` | data-structures | `src/info.c` | user-facing | B7 |
| `ArrayQ` | data-structures | `src/info.c` | user-facing | B7 |
| `ArrayRules` | data-structures | `src/info.c` | user-facing | B7 |
| `Band` | - | `src/info.c` | user-facing | B7 |
| `BesselYZero` | special-functions | `src/special_functions/besseljzero.c` | user-facing | B1 |
| `BetaRegularized` | special-functions | `src/special_functions/betaregularized.c` | user-facing | B1 |
| `BitAnd` | bitwise | `src/info.c` | user-facing | B9 |
| `BitClear` | bitwise | `src/info.c` | user-facing | B9 |
| `BitGet` | bitwise | `src/info.c` | user-facing | B9 |
| `BitNot` | bitwise | `src/info.c` | user-facing | B9 |
| `BitOr` | bitwise | `src/info.c` | user-facing | B9 |
| `BitSet` | bitwise | `src/info.c` | user-facing | B9 |
| `BitShiftLeft` | bitwise | `src/info.c` | user-facing | B9 |
| `BitShiftRight` | bitwise | `src/info.c` | user-facing | B9 |
| `BitXor` | bitwise | `src/info.c` | user-facing | B9 |
| `CDF` | machine-learning | `src/ml/dist.c` | user-facing | B9 |
| `CForm` | expression-information | `src/info.c` | user-facing | B6 |
| `CheckAbort` | control-flow | `src/core.c` | user-facing | B4 |
| `CholeskyDecomposition` | linear-algebra | `src/info.c` | user-facing | B7 |
| `CompiledFunction` | control-flow | `src/compile/compiled_function.c` | user-facing | B4 |
| `Coth` | - | `src/info.c` | user-facing | B3 |
| `CountRoots` | solutions-of-equations | `src/poly/countroots.c` | user-facing | B3 |
| `Csch` | - | `src/info.c` | user-facing | B3 |
| `CubeRoot` | special-functions | `src/info.c` | user-facing | B1 |
| `Cycles` | lists-and-iteration | `src/permutations.c` | user-facing | B8 |
| `DaubechiesWavelet` | special-functions | `src/wavelets.c` | user-facing | B2 |
| `DefaultValues` | - | `src/info.c` | user-facing | B8 |
| `DeleteFile` | file-io | `src/info.c` | user-facing | B5 |
| `Depth` | structural-manipulation | `src/info.c` | user-facing | B8 |
| `Dialog` | control-flow | `src/dialog.c` | stub | B4 |
| `DialogProlog` | - | `src/dialog.c` | stub | B4 |
| `DialogSymbols` | - | `src/dialog.c` | stub | B4 |
| `DirectedInfinity` | arithmetic | `src/complex.c` | user-facing | B3 |
| `Directory` | file-io | `src/info.c` | user-facing | B5 |
| `DirectoryName` | file-io | `src/info.c` | user-facing | B5 |
| `DirectoryQ` | file-io | `src/info.c` | user-facing | B5 |
| `DirectoryStack` | file-io | `src/info.c` | user-facing | B5 |
| `DirichletCondition` | - | `src/numerical_calculus/fem.c` | user-facing | B9 |
| `Dispatch` | assignment-and-rules | `src/replace.c` | user-facing | B8 |
| `DistributeDefinitions` | control-flow | `src/parallel.c` | stub | B4 |
| `DuplicateFreeQ` | structural-manipulation | `src/info.c` | user-facing | B8 |
| `Echo` | expression-information | `src/info.c` | user-facing | B6 |
| `EchoTiming` | time-and-date | `src/info.c` | user-facing | B6 |
| `Eigensystem` | linear-algebra | `src/info.c` | user-facing | B7 |
| `EllipticTheta` | special-functions | `src/special_functions/elliptic_theta.c` | user-facing | B1 |
| `EllipticThetaPrime` | special-functions | `src/special_functions/elliptic_theta.c` | user-facing | B1 |
| `Environment` | file-io | `src/info.c` | user-facing | B5 |
| `Exit` | control-flow | `src/quit.c` | user-facing | B4 |
| `ExponentialDistribution` | - | `src/ml/dist.c` | user-facing | B9 |
| `FileNameTake` | file-io | `src/info.c` | user-facing | B5 |
| `FileNames` | file-io | `src/info.c` | user-facing | B5 |
| `FileType` | file-io | `src/info.c` | user-facing | B5 |
| `FilterRules` | assignment-and-rules | `src/info.c` | user-facing | B8 |
| `FittedModel` | - | `src/ml/predict.c` | user-facing | B9 |
| `Format` | assignment-and-rules | `src/info.c` | user-facing | B8 |
| `FormatValues` | assignment-and-rules | `src/info.c` | user-facing | B8 |
| `FortranForm` | expression-information | `src/info.c` | user-facing | B6 |
| `GegenbauerC` | special-functions | `src/special_functions/gegenbauer.c` | user-facing | B1 |
| `GroupElements` | lists-and-iteration | `src/permutations.c` | user-facing | B8 |
| `GroupOrder` | lists-and-iteration | `src/permutations.c` | user-facing | B8 |
| `HaarWavelet` | special-functions | `src/wavelets.c` | user-facing | B2 |
| `HessenbergDecomposition` | linear-algebra | `src/info.c` | user-facing | B7 |
| `IntersectingQ` | structural-manipulation | `src/info.c` | user-facing | B8 |
| `InverseCDF` | - | `src/ml/dist.c` | user-facing | B9 |
| `InverseFunction` | expression-information | `src/info.c` | user-facing | B6 |
| `JacobiP` | special-functions | `src/special_functions/jacobi_p.c` | user-facing | B1 |
| `Kernels` | control-flow | `src/parallel.c` | stub | B4 |
| `KroneckerDelta` | special-functions | `src/info.c` | user-facing | B1 |
| `KroneckerProduct` | linear-algebra | `src/linalg/linalg.c` | user-facing | B7 |
| `LUBackSubstitution` | linear-algebra | `src/linalg/lubacksub.c` | user-facing | B7 |
| `LaunchKernels` | control-flow | `src/parallel.c` | stub | B4 |
| `LeanForm` | formal-verification | `src/info.c` | user-facing | B6 |
| `LinearSolveFunction` | - | `src/info.c` | user-facing | B7 |
| `LinkedList` | data-structures | `src/linkedlist.c` | user-facing | B7 |
| `Literal` | - | `src/info.c` | user-facing | B8 |
| `LowerTriangularMatrixQ` | linear-algebra | `src/info.c` | user-facing | B7 |
| `LowerTriangularize` | linear-algebra | `src/linalg/linalg.c` | user-facing | B7 |
| `MakeBoxes` | assignment-and-rules | `src/info.c` | user-facing | B8 |
| `MangoldtLambda` | number-theory | `src/numbertheory/mangoldtlambda.c` | user-facing | B3 |
| `MathieuC` | special-functions | `src/info.c` | user-facing | B2 |
| `MathieuCPrime` | special-functions | `src/info.c` | user-facing | B2 |
| `MathieuCharacteristicA` | special-functions | `src/special_functions/mathieu_char.c` | user-facing | B2 |
| `MathieuCharacteristicB` | special-functions | `src/special_functions/mathieu_char.c` | user-facing | B2 |
| `MathieuS` | special-functions | `src/info.c` | user-facing | B2 |
| `MathieuSPrime` | special-functions | `src/info.c` | user-facing | B2 |
| `MatrixExp` | linear-algebra | `src/info.c` | user-facing | B7 |
| `MatrixFunction` | linear-algebra | `src/info.c` | user-facing | B7 |
| `MatrixLog` | linear-algebra | `src/info.c` | user-facing | B7 |
| `MeijerGReduce` | special-functions | `src/info.c` | user-facing | B2 |
| `MemoryConstrained` | control-flow | `src/info.c` | user-facing | B4 |
| `Minors` | linear-algebra | `src/info.c` | user-facing | B7 |
| `Monitor` | control-flow | `src/frontend.c` | user-facing | B4 |
| `Multinomial` | arithmetic | `src/numbertheory/numbertheory.c` | user-facing | B3 |
| `NDEigensystem` | numerical-calculus | `src/numerical_calculus/fem.c` | user-facing | B9 |
| `NDEigenvalues` | - | `src/numerical_calculus/fem.c` | user-facing | B9 |
| `NDSolveValue` | numerical-calculus | `src/numerical_calculus/ndsolve.c` | user-facing | B9 |
| `NValues` | - | `src/info.c` | user-facing | B8 |
| `Needs` | expression-information | `src/info.c` | user-facing | B6 |
| `NeumannValue` | - | `src/numerical_calculus/fem.c` | user-facing | B9 |
| `Not` | control-flow | `src/boolean.c` | user-facing | B4 |
| `Off` | control-flow | `src/message.c` | user-facing | B4 |
| `On` | control-flow | `src/message.c` | user-facing | B4 |
| `OptionQ` | assignment-and-rules | `src/info.c` | user-facing | B8 |
| `Or` | - | `src/boolean.c` | user-facing | B4 |
| `Orthogonalize` | linear-algebra | `src/info.c` | user-facing | B7 |
| `Out` | - | `src/info.c` | user-facing | B6 |
| `Overflow` | - | `src/core.c` | user-facing | B3 |
| `PVector` | data-structures | `src/pvec_ops.c` | user-facing | B7 |
| `PVectorQ` | data-structures | `src/pvec_ops.c` | user-facing | B7 |
| `ParabolicCylinderD` | special-functions | `src/special_functions/parabolic_cylinder.c` | user-facing | B1 |
| `ParallelEvaluate` | control-flow | `src/parallel.c` | stub | B4 |
| `ParallelMap` | - | `src/parallel.c` | stub | B4 |
| `ParallelTable` | control-flow | `src/parallel.c` | stub | B4 |
| `ParentDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `PermutationCycles` | lists-and-iteration | `src/permutations.c` | user-facing | B8 |
| `PermutationGroup` | lists-and-iteration | `src/permutations.c` | user-facing | B8 |
| `PermutationList` | lists-and-iteration | `src/permutations.c` | user-facing | B8 |
| `Permute` | lists-and-iteration | `src/info.c` | user-facing | B8 |
| `Pop` | data-structures | `src/linkedlist.c` | user-facing | B7 |
| `PopFirst` | data-structures | `src/linkedlist.c` | user-facing | B7 |
| `PrependTo` | structural-manipulation | `src/info.c` | user-facing | B8 |
| `PrimePowerQ` | number-theory | `src/info.c` | user-facing | B3 |
| `PrintTemporary` | expression-information | `src/core.c` | stub | B6 |
| `Projection` | linear-algebra | `src/info.c` | user-facing | B7 |
| `Push` | data-structures | `src/linkedlist.c` | user-facing | B7 |
| `Quit` | control-flow | `src/quit.c` | user-facing | B4 |
| `RandomPrime` | random-number-generation | `src/info.c` | user-facing | B3 |
| `RatCanonCancel` | - | `src/poly/ratcanon.c` | internal entry point | B3 |
| `RatCanonNormalize` | - | `src/poly/ratcanon.c` | internal entry point | B3 |
| `ReadString` | file-io | `src/io/read.c` | user-facing | B5 |
| `RegionMeasure` | geometry | `src/geometry_curves.c` | user-facing | B9 |
| `ReplacePart` | assignment-and-rules | `src/replace.c` | user-facing | B8 |
| `ResetDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `RiemannR` | special-functions | `src/special_functions/riemannr.c` | user-facing | B1 |
| `RiemannSiegelTheta` | special-functions | `src/special_functions/riemann_siegel.c` | user-facing | B1 |
| `RiemannSiegelZ` | special-functions | `src/special_functions/riemann_siegel.c` | user-facing | B1 |
| `RotationMatrix` | linear-algebra | `src/linalg/rotationmatrix.c` | user-facing | B7 |
| `Sech` | - | `src/info.c` | user-facing | B3 |
| `SetDirectory` | file-io | `src/info.c` | user-facing | B5 |
| `Signature` | lists-and-iteration | `src/info.c` | user-facing | B8 |
| `SingularValueList` | linear-algebra | `src/info.c` | user-facing | B7 |
| `Skip` | file-io | `src/io/read.c` | user-facing | B5 |
| `SlashCommand` | control-flow | `src/frontend.c` | user-facing | B4 |
| `StringToStream` | file-io | `src/io/streams.c` | user-facing | B5 |
| `StruveL` | special-functions | `src/special_functions/struvel.c` | user-facing | B1 |
| `SubValues` | expression-information | `src/core.c` | user-facing | B6 |
| `Surd` | special-functions | `src/info.c` | user-facing | B1 |
| `SyntaxQ` | expression-information | `src/info.c` | user-facing | B6 |
| `TensorProduct` | linear-algebra | `src/info.c` | user-facing | B7 |
| `ToFileName` | file-io | `src/info.c` | user-facing | B5 |
| `Underflow` | - | `src/core.c` | user-facing | B3 |
| `Unitize` | elementary-functions | `src/info.c` | user-facing | B3 |
| `UpperTriangularize` | linear-algebra | `src/linalg/linalg.c` | user-facing | B7 |
| `WaveletFilterCoefficients` | special-functions | `src/wavelets.c` | user-facing | B2 |
| `WaveletPhi` | special-functions | `src/wavelets.c` | user-facing | B2 |
| `WaveletPsi` | special-functions | `src/wavelets.c` | user-facing | B2 |
| `WeberE` | special-functions | `src/special_functions/angerweber.c` | user-facing | B1 |
| `WeierstrassHalfPeriods` | special-functions | `src/special_functions/weierstrass.c` | user-facing | B2 |
| `WeierstrassInvariants` | special-functions | `src/special_functions/weierstrass.c` | user-facing | B2 |
| `WeierstrassP` | special-functions | `src/special_functions/weierstrass.c` | user-facing | B2 |
| `WeierstrassPPrime` | special-functions | `src/special_functions/weierstrass.c` | user-facing | B2 |
| `WeierstrassSigma` | special-functions | `src/special_functions/weierstrass.c` | user-facing | B2 |
| `WeierstrassZeta` | special-functions | `src/special_functions/weierstrass.c` | user-facing | B2 |
| `WhenEvent` | - | `src/numerical_calculus/ndsolve.c` | user-facing | B9 |
| `ZetaZero` | special-functions | `src/special_functions/zetazero.c` | user-facing | B1 |
